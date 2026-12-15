#' Test repeated categorical measurements
#' @param data A data frame.
#' @param measures Repeated binary columns selected with tidyselect syntax.
#' @param id Deprecated and ignored: the data are wide, one row per subject,
#'   so rows already identify subjects. Supplying it gives a warning.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param event Level whose proportion is plotted. Default `NULL` uses the
#'   second level over all measures (the level coded 1 for the test).
#'   Cochran's Q does not depend on this choice; only the plot changes.
#' @param event_label Optional words for the plotted level in the y label and
#'   caption, for example `"good status"` when `event = 1` on 0/1 columns.
#'   Default `NULL` uses the level itself.
#' @details
#' All measures are recoded on their common set of levels (the same coding as
#' the plot), so a column with a single observed level keeps its meaning; the
#' `event` level is coded 1. Cochran's Q tests that the responses are
#' exchangeable across measures within subjects, which implies equal
#' proportions; it does not test equal proportions alone when the
#' correlations between measures differ.
#'
#' The effect size is Kendall's W computed as \eqn{Q / (n(k - 1))} (Kendall's
#' W of the binary responses, Friedman with ties), labelled with the 0.1, 0.3,
#' 0.5 cut-offs.
#' @return A `testflow` object with class `testflow_repeated_categorical`. The
#' object is a list containing the cleaned repeated categorical data,
#' descriptive counts, assumption checks, Cochran Q test result with null
#' hypothesis, pairwise McNemar post-hoc comparisons, effect size, optional
#' `ggplot`, original call, and report text.
#' @references
#' Cochran, W. G. (1950). The comparison of percentages in matched samples.
#' \emph{Biometrika}, 37(3/4), 256-266.
#'
#' McNemar, Q. (1947). Note on the sampling error of the difference between
#' correlated proportions or percentages. \emph{Psychometrika}, 12(2), 153-157.
#' @export
testrepeatedcategorical <- function(data, measures, id = NULL, alpha = 0.05, plot = TRUE, na.rm = TRUE, event = NULL,
                                    event_label = NULL) {
  if (!missing(id)) warning("`id` is deprecated and ignored: wide data have one row per subject.", call. = FALSE)
  measure_nms <- tidyselect_names(data, {{ measures }})
  warn_if_two_measures_repeated(measure_nms)
  for (nm in measure_nms) warn_if_nonbinary(data[[nm]], paste0("`", nm, "`"))
  df <- drop_missing(data, measure_nms, na.rm = na.rm)
  # One level set for all measures: a constant column must not be recoded on its own.
  lv <- levels(catlev(unlist(lapply(df[measure_nms], catlev)))); ev <- event %||% lv[min(2, length(lv))]
  if (is.logical(ev)) ev <- c("No", "Yes")[ev + 1]
  lv <- c(setdiff(lv, ev), ev)
  mat <- matrix(vapply(df[measure_nms], function(x) match(as.character(catlev(x)), lv) - 1L, integer(nrow(df))),
                nrow(df), dimnames = list(NULL, measure_nms))
  warn_if(length(lv) > 2, "Repeated categorical measures should be binary after recoding.")
  test <- cochran_q_test(mat)
  col_sums <- colSums(mat)
  counts <- .bt(time = names(col_sums), success = as.integer(col_sums))
  w <- unname(test$statistic) / (nrow(mat) * (ncol(mat) - 1))
  effect <- .bt(name = "Kendall's W from Cochran Q", estimate = w, magnitude = magnitude_w(w))
  plt <- if (plot) {
    el <- event_label %||% ev
    k <- colSums(mat == 1); n <- nrow(df)
    ci <- t(vapply(k, function(x) wilson_ci(x, n, alpha), numeric(2)))
    pd <- data.frame(time = factor(measure_nms, measure_nms), p = k / n, lo = ci[, 1], hi = ci[, 2])
    ggplot2::ggplot(pd, ggplot2::aes(x = .data$time, y = .data$p, group = 1)) +
      ggplot2::geom_line(colour = TFCOL[["a1"]]) +
      ggplot2::geom_pointrange(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), colour = TFCOL[["a1"]]) +
      ggplot2::scale_y_continuous(labels = function(b) paste0(100 * b, "%")) +
      ggplot2::labs(subtitle = plot_subtitle("Cochran Q test", test), caption = paste0(
        "Points: percent with ", el, " and ", 100 * (1 - alpha), "% Wilson CI (n = ", n, ")."),
        x = NULL, y = paste0("Percent ", el)) +
      tftheme()
  } else NULL
  h0 <- paste0("H0: responses are exchangeable across ", paste(measure_nms, collapse = ", "),
               " (implies equal proportions of ", ev, ").")
  pw <- mcnemar_pairs(mat, measure_nms)
  out <- new_testflow("repeated_categorical", "repeated categorical measurements", paste(measure_nms, collapse = ", "), data = df, descriptives = counts, assumptions = assumption_checks(assumption_check("Repeated binary measurements", "assumed", "Same subjects should be measured at 3 or more time points."), assumption_check("Complete repeated data", ifelse(nrow(df) == nrow(mat), "acceptable", "warning"), "Missingness should be handled explicitly or via complete-case analysis.")), recommended = list(test = "Cochran Q test"), primary_test = add_null_hypothesis(safe_tidy_htest(test, "Cochran Q test"), h0), alternative_tests = list(pairwise_mcnemar = pw), posthoc = pw, effect_size = effect, plot = plt, call = match.call(), subclass = "repeated_categorical")
  out$interpretation <- make_report(out, alpha)
  out
}

# Pairwise McNemar tests on tables built on factor(0:1), so a constant measure still gives a 2 x 2 table.
mcnemar_pairs <- function(mat, nms, p.adjust.method = "BH") {
  f <- function(x) factor(x, 0:1)
  out <- .map_dfr(utils::combn(seq_along(nms), 2, simplify = FALSE), function(i) {
    t <- suppressWarnings(stats::mcnemar.test(table(f(mat[, i[1]]), f(mat[, i[2]]))))
    .bt(group1 = nms[i[1]], group2 = nms[i[2]], method = "McNemar test", statistic = unname(t$statistic), p = t$p.value)
  })
  out$p.adj <- stats::p.adjust(out$p, p.adjust.method); out$p.adjust.method <- p.adjust.method
  out
}
