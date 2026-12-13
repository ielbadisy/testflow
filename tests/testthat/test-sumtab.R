test_that("sumtab builds grouped numeric and categorical summaries", {
  dat <- .bt(
    age = c(10, 12, 20, 22),
    sex = factor(c("female", "male", "female", "male")),
    treatment = rep(c("A", "B"), each = 2)
  )

  out <- sumtab(~ age + sex | treatment, dat)

  expect_s3_class(out, "basetable")
  expect_equal(out$variable, c("age", "sex", "sex"))
  expect_true(all(c("Overall (n = 4)", "A (n = 2)", "B (n = 2)") %in% names(out)))
  expect_match(out[["Overall (n = 4)"]][1], "16.0")
  expect_match(out[["A (n = 2)"]][2], "1 \\(50.0%\\)")
})

test_that("sumtab adds one p-value and selected test per variable", {
  set.seed(1)
  dat <- .bt(
    y = c(stats::rnorm(40), stats::rnorm(40, 0.5)),
    x = rep(c("yes", "no"), 40),
    g = rep(c("A", "B"), each = 40)
  )

  out <- sumtab(~ y + x | g, dat, p_value = TRUE, method = "auto")

  expect_true(all(c("p.value", "test") %in% names(out)))
  expect_equal(out$test[out$variable == "y"][1], "Student independent t-test")
  expect_equal(out$test[out$variable == "x"][1], "Chi-square test of independence")
  expect_true(is.na(out$p.value[out$variable == "x"][2]))
})

test_that("sumtab selects multi-group numeric tests", {
  set.seed(2)
  dat <- .bt(
    y = stats::rnorm(90),
    g = rep(c("A", "B", "C"), each = 30)
  )

  out <- sumtab(~ y | g, dat, p_value = TRUE, method = "auto")

  expect_equal(out$test[1], "One-way ANOVA")
  expect_false(is.na(out$p.value[1]))
})

test_that("sumtab selects Fisher exact test for sparse categorical tables", {
  dat <- .bt(
    x = c("yes", "yes", "yes", "no", "no", "yes"),
    g = c("A", "A", "B", "B", "B", "B")
  )

  out <- sumtab(~ x | g, dat, p_value = TRUE)

  expect_equal(out$test[1], "Fisher exact test")
  expect_false(is.na(out$p.value[1]))
})

test_that("sumtab handles non-syntactic column names", {
  dat <- .bt(
    `weird-name here` = c(stats::rnorm(20), stats::rnorm(20, 1)),
    grp = rep(c("A", "B"), each = 20)
  )

  out <- sumtab(~ `weird-name here` | grp, dat, p_value = TRUE)

  expect_equal(out$variable, "weird-name here")
  expect_false(is.na(out$p.value[1]))
})

test_that("sumtab falls back to chi-square when Fisher's exact test overflows", {
  set.seed(3)
  dat <- .bt(
    cat = sample(paste0("cat", 1:40), 200, replace = TRUE),
    grp = sample(c("A", "B"), 200, replace = TRUE)
  )

  expect_warning(
    out <- sumtab(~ cat | grp, dat, p_value = TRUE),
    "too many levels"
  )

  expect_equal(out$test[1], "Chi-square test of independence")
  expect_false(is.na(out$p.value[1]))
})

test_that("sumtab validates formula shape and selected columns", {
  dat <- .bt(x = 1:3)

  expect_error(sumtab(x ~ 1, dat), "one-sided")
  expect_error(sumtab(~ missing, dat), "Missing required column")
})

test_that("sumtab method fixes the numeric test for every variable", {
  set.seed(7)
  d <- data.frame(y = rexp(60), z = rnorm(60), x = rep(c("u", "v", "v"), 20), g = rep(c("a", "b"), each = 30), k = rep(c("a", "b", "c"), 20))
  two <- lapply(c(welch = "welch", student = "student", wilcoxon = "wilcoxon"),
                function(m) sumtab(~ y + z + x | g, d, p_value = TRUE, p_digits = 8, method = m))
  p <- function(s) as.numeric(s$p.value[1:2])
  expect_equal(two$welch$test[1:3], c("Welch t-test", "Welch t-test", "Chi-square test of independence"))
  expect_equal(p(two$welch), c(stats::t.test(y ~ g, d)$p.value, stats::t.test(z ~ g, d)$p.value), tolerance = 1e-6)
  expect_equal(p(two$student)[1], stats::t.test(y ~ g, d, var.equal = TRUE)$p.value, tolerance = 1e-6)
  expect_equal(p(two$wilcoxon)[1], stats::wilcox.test(y ~ g, d, exact = FALSE)$p.value, tolerance = 1e-6)
  expect_equal(p(two$welch)[1], testtwogroups(y ~ g, d, plot = FALSE)$primary_test$p.value, tolerance = 1e-6)
  multi <- vapply(c("welch", "student", "wilcoxon"), function(m) sumtab(~ y | k, d, p_value = TRUE, method = m)$test[1], "")
  expect_equal(unname(multi), c("Welch ANOVA", "One-way ANOVA", "Kruskal-Wallis test"))
  expect_identical(sumtab(~ y + z | g, d, p_value = TRUE), sumtab(~ y + z | g, d, p_value = TRUE, method = "welch"))
})
