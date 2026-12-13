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
#' @param data A data frame.
#' @param outcome Categorical outcome column.
#' @param p Expected probabilities, or `NULL` for equal probabilities.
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
#' @export
testmultinomial <- function(data, outcome, p = NULL, alpha = 0.05, plot = TRUE, na.rm = TRUE) {
  outcome_nm <- rlang::as_name(rlang::ensym(outcome))
  df <- drop_missing(data, outcome_nm, na.rm = na.rm)
  counts <- as.numeric(table(df[[outcome_nm]]))
  levels <- names(table(df[[outcome_nm]]))
  warn_if(length(counts) < 2, "Multinomial goodness-of-fit requires at least two outcome categories.")
  if (is.null(p)) {
    warning("No expected probabilities supplied; using equal probabilities.", call. = FALSE)
    p <- rep(1 / length(counts), length(counts))
  }
  expected <- sum(counts) * p
  chisq <- suppressWarnings(stats::chisq.test(x = counts, p = p))
  expected_ok <- all(expected >= 5)
  pairwise <- .map_dfr(seq_along(counts), function(i) {
    bt <- stats::binom.test(counts[i], sum(counts), p = p[i])
    .bt(level = levels[i], observed = counts[i], expected = expected[i], p = bt$p.value)
  })
  pairwise$p.adj <- stats::p.adjust(pairwise$p, method = "BH")
  pairwise$p.adjust.method <- "BH"
  w <- sqrt(unname(chisq$statistic) / sum(counts))
  effect <- .bt(name = "Cohen's w", estimate = w, magnitude = magnitude_cramers_v(w))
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
  h0 <- paste0("H0: the distribution of ", outcome_nm, " follows the expected probabilities.")
  out <- new_testflow("multinomial", "one multinomial categorical variable", outcome_nm, data = df, descriptives = descriptives_categorical(df, outcome_nm), assumptions = assumption_checks(check_independence_note(), assumption_check("Expected category counts", ifelse(expected_ok, "acceptable", "warning"), ifelse(expected_ok, "Chi-square approximation is reasonable.", "Some expected counts are small; consider exact or simulation-based alternatives."), details = paste0("min expected = ", format(min(expected), digits = 3)))), recommended = list(test = "Chi-square goodness-of-fit", rationale = ifelse(expected_ok, "Expected counts are adequate.", "Expected counts are small; interpret the chi-square approximation with caution.")), primary_test = add_null_hypothesis(safe_tidy_htest(chisq, "Chi-square goodness-of-fit"), h0), alternative_tests = list(pairwise_binomial = pairwise), effect_size = effect, plot = plt, call = match.call(), subclass = "multinomial")
  out$posthoc <- pairwise
  out$interpretation <- make_report(out, alpha)
  out
}
