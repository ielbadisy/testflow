#' Test multinomial goodness of fit
#'
#' @description
#' Tests whether the observed category proportions of one categorical
#' variable match a set of expected proportions (Pearson chi-square
#' goodness-of-fit test). This is not multinomial (polytomous) logistic
#' regression: there are no predictors and no coefficients. For a
#' multinomial regression model use, for example, `nnet::multinom()`.
#'
#' @details
#' Results follow the usual testflow layout; there is no `$result` element.
#' The chi-square test is in `$primary_test` (`statistic`, `parameter` (df),
#' `p.value`). `$posthoc` has one row per category with the observed and
#' expected counts and an exact binomial test of that category's proportion
#' against its expected proportion (`p`), with Benjamini-Hochberg adjusted
#' p-values (`p.adj`).
#'
#' When `p` comes from parameters estimated on the same counts (for example a
#' binomial or Poisson fit), the null is composite and the reference
#' distribution has \eqn{k - 1 - m} degrees of freedom, with \eqn{m} =
#' `estimated` (Fisher 1924; Cramer 1946, Sec. 30.3), valid for estimates
#' from the grouped data (multinomial ML or minimum chi-square). The
#' statistic is unchanged; only the df and the p-value move, and the
#' assumption checks say so. Same df as `vcd::goodfit()`.
#'
#' The effect size is Cohen's \eqn{w = \sqrt{\chi^2 / n}} with a
#' \eqn{1 - \alpha} confidence interval from the noncentral chi-square on the
#' test's df: the noncentralities \eqn{\lambda_L, \lambda_U} at which the
#' observed \eqn{\chi^2} is the \eqn{1 - \alpha/2} and \eqn{\alpha/2}
#' quantile (0 when not attainable) give \eqn{w = \sqrt{\lambda / n}},
#' capped at the largest possible \eqn{\sqrt{1/\min(p) - 1}}; as
#' `effectsize::cohens_w(p = , alternative = "two.sided")`.
#'
#' The null probabilities are stated in the null hypothesis (and so in the
#' report): "equally likely" when `p = NULL`, otherwise the vector `p`.
#' @param data A data frame.
#' @param outcome Categorical outcome column.
#' @param p Expected probabilities, or `NULL` (default) for equal
#'   probabilities 1/k.
#' @param estimated Number of parameters estimated from the same counts to
#'   build `p` (default 0). The df become \eqn{k - 1 -} `estimated`.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @return A `testflow` object with class `testflow_multinomial`. The object is
#' a list containing the cleaned data, categorical descriptives, assumption
#' checks, recommended goodness-of-fit test, primary chi-square result with null
#' hypothesis, BH-adjusted per-category binomial checks, effect-size summary, optional
#' `ggplot`, original call, and report text.
#' @references
#' Pearson, K. (1900). On the criterion that a given system of deviations from
#' the probable in the case of a correlated system of variables is such that it
#' can be reasonably supposed to have arisen from random sampling.
#' \emph{Philosophical Magazine}, 50(302), 157-175.
#'
#' Fisher, R. A. (1924). The conditions under which chi square measures the
#' discrepancy between observation and hypothesis. \emph{Journal of the Royal
#' Statistical Society}, 87(3), 442-450.
#'
#' Cramer, H. (1946). \emph{Mathematical Methods of Statistics}. Princeton.
#' @export
testmultinomial <- function(data, outcome, p = NULL, alpha = 0.05, plot = TRUE, na.rm = TRUE, estimated = 0) {
  outcome_nm <- rlang::as_name(rlang::ensym(outcome))
  df <- drop_missing(data, outcome_nm, na.rm = na.rm)
  counts <- as.numeric(table(df[[outcome_nm]]))
  levels <- names(table(df[[outcome_nm]]))
  warn_if(length(counts) < 2, "Multinomial goodness-of-fit requires at least two outcome categories.")
  k <- length(counts); eq <- is.null(p)
  if (eq) p <- rep(1 / k, k)
  df_gof <- k - 1 - estimated
  if (df_gof < 1) stop("`estimated` must leave at least 1 degree of freedom (k - 1 - estimated >= 1).", call. = FALSE)
  expected <- sum(counts) * p
  chisq <- suppressWarnings(stats::chisq.test(x = counts, p = p))
  if (estimated > 0) {
    chisq$parameter[] <- df_gof; chisq$p.value <- stats::pchisq(chisq$statistic[[1]], df_gof, lower.tail = FALSE)
  }
  expected_ok <- all(expected >= 5)
  pairwise <- .map_dfr(seq_along(counts), function(i) {
    bt <- stats::binom.test(counts[i], sum(counts), p = p[i])
    .bt(level = levels[i], observed = counts[i], expected = expected[i], p = bt$p.value)
  })
  pairwise$p.adj <- stats::p.adjust(pairwise$p, method = "BH")
  pairwise$p.adjust.method <- "BH"
  w <- sqrt(unname(chisq$statistic) / sum(counts))
  ci <- wci(unname(chisq$statistic), df_gof, sum(counts), alpha, sqrt(1 / min(p) - 1))
  effect <- .bt(name = "Cohen's w", estimate = w, magnitude = magnitude_w(w), conf.low = ci[1], conf.high = ci[2],
                conf.level = 1 - alpha)
  plt <- if (plot) {
    pd <- data.frame(level = factor(levels, levels), O = counts, E = expected, r = (counts - expected) / sqrt(expected))
    ggplot2::ggplot(pd, ggplot2::aes(x = .data$level)) +
      ggplot2::geom_col(ggplot2::aes(y = .data$O), width = 0.6, fill = TFCOL[["line"]]) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$E, ymax = .data$E), width = 0.75, colour = TFCOL[["a1"]],
                             linewidth = 0.9) +
      ggplot2::geom_text(ggplot2::aes(y = pmax(.data$O, .data$E), label = sprintf("%+.1f", .data$r)), vjust = -0.5,
                         size = 3, colour = TFCOL[["ink"]]) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(c(0, 0.1))) +
      ggplot2::labs(subtitle = plot_subtitle("Chi-square goodness-of-fit", chisq),
                    caption = "Bars: observed; blue: expected; numbers: residuals (O - E)/sqrt(E).",
                    x = outcome_nm, y = "Count") +
      tftheme() + ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
  } else NULL
  pv <- paste0(levels, ": ", signif(p, 3), collapse = ", ")
  h0 <- if (eq) paste0("H0: the ", k, " categories of ", outcome_nm, " are equally likely (p = 1/", k, " each).") else
    paste0("H0: the distribution of ", outcome_nm, " follows p = (", pv, ")",
           if (estimated > 0) paste0(", with ", estimated, " parameter", if (estimated > 1) "s", " estimated from the data"), ".")
  est_chk <- if (estimated > 0) assumption_check("Estimated parameters", "assumed", paste0(
    estimated, " parameter", if (estimated > 1) "s", " estimated from the counts: df = k - 1 - ", estimated, " = ", df_gof,
    "."), details = "valid for grouped-data (multinomial ML or minimum chi-square) estimates")
  out <- new_testflow("multinomial", "one multinomial categorical variable", outcome_nm, data = df, descriptives = descriptives_categorical(df, outcome_nm), assumptions = assumption_checks(check_independence_note(), est_chk, assumption_check("Expected category counts", ifelse(expected_ok, "acceptable", "warning"), ifelse(expected_ok, "Chi-square approximation is reasonable.", "Some expected counts are small; consider exact or simulation-based alternatives."), details = paste0("min expected = ", format(min(expected), digits = 3)))), recommended = list(test = "Chi-square goodness-of-fit", rationale = ifelse(expected_ok, "Expected counts are adequate.", "Expected counts are small; interpret the chi-square approximation with caution.")), primary_test = add_null_hypothesis(safe_tidy_htest(chisq, "Chi-square goodness-of-fit"), h0), alternative_tests = list(pairwise_binomial = pairwise), effect_size = effect, plot = plt, call = match.call(), subclass = "multinomial")
  out$posthoc <- pairwise
  out$interpretation <- make_report(out, alpha)
  out
}
