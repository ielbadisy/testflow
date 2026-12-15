#' Return a ready-to-use testflow report
#' @param x A testflow object.
#' @param ... Unused.
#' @return A length-one character vector containing a plain-language summary of
#' the workflow result, including the design, recommended test, p-value, effect
#' size when reported, and null hypothesis when available.
#' @export
report <- function(x, ...) {
  UseMethod("report")
}

#' @export
report.testflow <- function(x, ...) {
  x$interpretation %||% make_report(x)
}

#' Return a ready-to-use testflow report
#' @param x A testflow object.
#' @return A length-one character vector containing the same report text as
#' [report()] for a `testflow` object.
#' @export
reporttest <- function(x) {
  report(x)
}

make_report <- function(x, alpha = 0.05) {
  if (identical(x$workflow, "outliers")) {
    n <- primary_statistic(x)
    return(paste0("The outlier workflow flagged ", format_count(n), " ", ifelse(n == 1, "row", "rows"), " for review."))
  }

  if (identical(x$workflow, "factorial") && "term" %in% names(x$primary_test)) {
    return(paste0(
      "The ", x$design, " workflow for ", x$outcome %||% "the outcome",
      " used ", x$primary_test$method[[1]], " with one test per term. ",
      paste(factorial_terms_text(x, alpha), collapse = "; "), ". ",
      paste(x$primary_test$null_hypothesis, collapse = " ")
    ))
  }

  p <- primary_p(x)
  method <- x$recommended$test %||% x$recommended
  effect <- x$effect_size
  eci <- if (!is.null(effect) && nrow(effect) && all(c("conf.low", "conf.high") %in% names(effect)) &&
             !anyNA(c(effect$conf.low[1], effect$conf.high[1])))
    paste0(", ", primary_ci_level_text(effect[1, ]), " CI [", format_stat(effect$conf.low[1]), ", ",
           format_stat(effect$conf.high[1]), "]") else ""
  effect_text <- if (is.null(effect) || nrow(effect) == 0 || is.na(effect$estimate[1])) {
    ""
  } else if (is.na(effect$magnitude[1])) {
    paste0(" The effect size (", effect$name[1], ") was ", format_stat(effect$estimate[1]), eci, ".")
  } else {
    paste0(" The effect size was ", effect$magnitude[1], " (", effect$name[1], " = ", format_stat(effect$estimate[1]),
           eci, ").")
  }
  ci <- primary_ci(x)
  ci_text <- if (any(is.na(ci))) "" else paste0(" The ", primary_ci_level_text(x), " confidence interval was [", format_stat(ci[1]), ", ", format_stat(ci[2]), "].")
  h0 <- primary_h0(x)
  h0_text <- if (is.na(h0)) "" else paste0(" ", h0)
  if (is.na(p)) {
    return(paste0(
      "The ", x$design, " workflow for ", x$outcome %||% "the outcome", " could not compute a p-value for ", method,
      ": the data have too little variation or too few values for this test.", h0_text
    ))
  }
  result <- ifelse(p < alpha, "showed a statistically significant result", "did not show a statistically significant result")
  paste0(
    "The ", x$design, " workflow for ", x$outcome %||% "the outcome",
    " ", result, " using ", method, ", ", primary_text(x), ".", ci_text, effect_text, h0_text
  )
}
