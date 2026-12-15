#' Test one numeric sample against a reference value
#' @param data A data frame.
#' @param outcome Numeric outcome column.
#' @param mu Reference value.
#' @param alternative Alternative hypothesis.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param method Primary test. `"t"` (default) or `"wilcoxon"` fixes it, and the
#'   pre-tests are then descriptive checks only. `"auto"` picks it from the
#'   pre-tests (the default before 1.2.0). The
#'   `"auto"` choice can switch from a test of means to a rank test, which
#'   answers a different question.
#' @return A `testflow` object with class `testflow_one_sample`. The object is
#' a list containing the cleaned data, descriptive statistics, assumption
#' checks, recommended test, primary test result with null hypothesis,
#' alternative test results, effect size, optional `ggplot`, original call, and
#' report text. `$alternative_tests$median_ci` holds the distribution-free
#' confidence interval for the median: with \eqn{k} the \eqn{\alpha/2}
#' quantile of Binomial(\eqn{n}, 0.5), the interval is
#' \eqn{[x_{(k)}, x_{(n-k+1)}]} and its achieved coverage
#' \eqn{1 - 2P(B \le k - 1)} (at least \eqn{1 - \alpha}) is in `conf.level`;
#' the bounds are `NA` when \eqn{n} is too small for that coverage.
#'
#' With `method = "wilcoxon"` the primary test carries the Hodges-Lehmann
#' pseudo-median (the median of the Walsh averages) with its
#' \eqn{1 - \alpha} CI, as `stats::wilcox.test(conf.int = TRUE, exact =
#' FALSE)`, and `$effect_size` is the matched-pairs rank-biserial correlation
#' \eqn{r = (T^+ - T^-)/(T^+ + T^-)} of `outcome - mu` (zeros dropped),
#' positive when values tend to lie above `mu`. With a one-sided
#' `alternative` the stated null is one-sided, e.g. "the population mean is at
#' most mu".
#' @references
#' Conover, W. J. (1999). \emph{Practical Nonparametric Statistics} (3rd ed.).
#' Wiley. Section 3.2.
#'

#' Gosset, W. S. (1908). The probable error of a mean. \emph{Biometrika},
#' 6(1), 1-25.
#'
#' Wilcoxon, F. (1945). Individual comparisons by ranking methods.
#' \emph{Biometrics Bulletin}, 1(6), 80-83.
#' @export
testonesample <- function(data, outcome, mu = 0, alternative = c("two.sided", "less", "greater"), alpha = 0.05, plot = TRUE, na.rm = TRUE,
                          method = c("t", "wilcoxon", "auto")) {
  method <- match.arg(method)
  alternative <- match.arg(alternative)
  outcome_nm <- rlang::as_name(rlang::ensym(outcome))
  df <- drop_missing(data, outcome_nm, na.rm = na.rm)
  normality <- check_normality(df, outcome_nm, alpha = alpha)
  recommendation <- switch(method, auto = recommend_one_sample(normality), t = "One-sample t-test", wilcoxon = "Wilcoxon signed-rank test")
  xval <- df[[outcome_nm]]
  symmetry <- check_symmetry(xval - mu, alpha)
  independence <- check_independence_note()
  ttest <- try_test(stats::t.test(xval, mu = mu, alternative = alternative))
  wilcox <- try_test(stats::wilcox.test(xval, mu = mu, alternative = alternative, exact = FALSE, conf.int = TRUE,
                                        conf.level = 1 - alpha))
  signs <- sign_test(xval - mu, alternative)
  wil <- recommendation != "One-sample t-test"
  primary <- if (wil) wilcox else ttest
  effect <- if (wil) rank_biserial_one_sample(xval, mu) else cohens_d_one_sample(xval, mu)
  plt <- if (plot) make_plot("one_sample", df, outcome_nm, recommended = recommendation, primary = primary, effect = effect, extra = list(mu = mu, median_ci = median_ci_binom(xval, alpha))) else NULL
  h0 <- h0_one(outcome_nm, mu, alternative, "mean"); h0_rank <- h0_one(outcome_nm, mu, alternative, "pseudo-median")
  out <- new_testflow("one_sample", "one numerical sample", outcome_nm, data = df, descriptives = descriptives_numeric(df, outcome_nm), assumptions = assumption_checks(independence, normality, symmetry), recommended = list(test = recommendation, rationale = if (method == "auto") recommend_rationale(recommendation, normality, alpha = alpha) else fixed_rationale(method)), primary_test = add_null_hypothesis(safe_tidy_htest(primary, recommendation), if (recommendation == "One-sample t-test") h0 else h0_rank), alternative_tests = list(t_test = add_null_hypothesis(safe_tidy_htest(ttest, "One-sample t-test"), h0), wilcox = add_null_hypothesis(safe_tidy_htest(wilcox, "Wilcoxon signed-rank test"), h0_rank), sign = add_null_hypothesis(safe_tidy_htest(signs, "Sign test"), if (alternative == "two.sided") "H0: observations are equally likely to be above or below the reference value." else h0_one(outcome_nm, mu, alternative, "median")), median_ci = median_ci_binom(xval, alpha)), effect_size = effect, plot = plt, call = match.call(), subclass = "one_sample")
  out$interpretation <- make_report(out, alpha)
  out
}

# Null hypothesis text; one-sided when `alternative` is.
h0_one <- function(outcome, mu, alternative, what) {
  if (alternative == "two.sided") return(if (what == "mean") h0_mean_equal(outcome) else h0_rank_equal(outcome))
  paste0("H0: the population ", what, " of ", outcome, " is ", if (alternative == "greater") "at most " else "at least ",
         format_stat(mu), if (what == "pseudo-median") " (signed-rank test, not a test of the mean)", ".")
}

# Matched-pairs rank-biserial r of x - mu (zeros dropped), as for paired data; magnitude on the 0.1/0.3/0.5 scale.
rank_biserial_one_sample <- function(x, mu = 0) {
  e <- rank_biserial_paired(rep(mu, length(x)), x)
  e$name <- "Matched-pairs rank-biserial r"; e$magnitude <- magnitude_w(e$estimate)
  e
}

sign_test <- function(d, alternative) {
  if (all(d == 0)) return(na_htest(c("number of successes" = 0), c("number of trials" = 0), "Sign test"))
  stats::binom.test(sum(d > 0), sum(d != 0), p = 0.5, alternative = alternative)
}

# Order-statistic (binomial) CI for the median; same as DescTools::MedianCI(method = "exact").
median_ci_binom <- function(x, alpha = 0.05) {
  n <- length(x); s <- sort(x); k <- stats::qbinom(alpha / 2, n, 0.5)
  ok <- k >= 1
  .bt(method = "Order-statistic (binomial) CI for the median", estimate = stats::median(x),
      conf.low = if (ok) s[k] else NA_real_, conf.high = if (ok) s[n - k + 1] else NA_real_,
      conf.level = if (ok) 1 - 2 * stats::pbinom(k - 1, n, 0.5) else NA_real_, rank = k)
}
