#' Compare paired before and after numeric measurements
#' @param formula A formula such as `after ~ before`, or a data frame when using data-first style.
#' @param data A data frame, or the before column when using data-first style.
#' @param after After column. Optional when using formula style.
#' @param alternative Alternative hypothesis.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param group Optional name of a grouping column (for example the trial
#'   arm). The plot is then faceted by group, with the mean and 95% CI per
#'   group; the tests stay on all pairs. Default `NULL` (one panel).
#' @param method Primary test. `"t"` (default) or `"wilcoxon"` fixes it, and the
#'   pre-tests are then descriptive checks only. `"auto"` picks it from the
#'   pre-tests (the default before 1.2.0). The
#'   `"auto"` choice can switch from a test of means to a rank test, which
#'   answers a different question.
#' @return A `testflow` object with class `testflow_paired`. The object is a
#' list containing the cleaned paired data, paired difference, descriptive
#' statistics, assumption checks, recommended paired test, primary test result
#' with null hypothesis, alternative test results, effect size, optional
#' `ggplot`, original call, and report text.
#'
#' `$effect_size` always starts with Cohen's dz. When the primary test is the
#' Wilcoxon signed-rank test, a second row gives the matched-pairs
#' rank-biserial correlation r_c = (T+ - T-) / (T+ + T-) (ranks of the
#' non-zero |after - before|), the effect size that matches that test. Its
#' magnitude uses the 0.1 / 0.3 / 0.5 thresholds for |r_c| (negligible,
#' small, moderate, large).
#' @export
testpaired <- function(formula, data, after = NULL, alternative = c("two.sided", "less", "greater"), alpha = 0.05, plot = TRUE, na.rm = TRUE,
                       group = NULL, method = c("t", "wilcoxon", "auto")) {
  method <- match.arg(method)
  alternative <- match.arg(alternative)
  first_expr <- tf_formula_arg(substitute(formula), parent.frame())
  second_expr <- tf_formula_arg(substitute(data), parent.frame())
  is_formula_call <- inherits(first_expr, "formula") ||
    (is.call(first_expr) && identical(first_expr[[1]], as.name("~"))) ||
    inherits(second_expr, "formula") ||
    (is.call(second_expr) && identical(second_expr[[1]], as.name("~")))
  vars <- resolve_formula_pair(first_expr, second_expr, substitute(after), missing(after), rhs_label = "before")
  if (is_formula_call) {
    after_nm <- vars$outcome
    before_nm <- vars$group
  } else {
    before_nm <- vars$outcome
    after_nm <- vars$group
  }
  data_obj <- resolve_data_first_or_formula(formula, data)
  df <- drop_missing(data_obj, c(before_nm, after_nm, group), na.rm = na.rm)
  df$row_id <- seq_len(nrow(df))
  df$diff <- df[[after_nm]] - df[[before_nm]]
  normality <- check_normality(df, "diff", alpha = alpha)
  symmetry <- check_symmetry(df$diff, alpha)
  symmetry$name <- "Symmetry of paired differences"
  outliers <- check_outliers(df$diff)
  recommendation <- switch(method, auto = recommend_paired(normality), t = "Paired t-test", wilcoxon = "Wilcoxon signed-rank test")
  ttest <- try_test(stats::t.test(df[[after_nm]], df[[before_nm]], paired = TRUE, alternative = alternative))
  wilcox <- stats::wilcox.test(df[[after_nm]], df[[before_nm]], paired = TRUE, alternative = alternative, exact = FALSE,
                               conf.int = length(unique(df$diff)) > 1)
  signs <- sign_test(df$diff, alternative)
  primary <- if (recommendation == "Paired t-test") ttest else wilcox
  effect <- cohens_d_paired(df[[before_nm]], df[[after_nm]])
  if (recommendation != "Paired t-test") {
    rb <- rank_biserial_paired(df[[before_nm]], df[[after_nm]]); rb$magnitude <- magnitude_w(rb$estimate)
    effect <- .rbind_rows(list(effect, rb))
  }
  long <- .pivot_longer_simple(df, c(before_nm, after_nm), "time", "value")
  long$time <- factor(long$time, c(before_nm, after_nm))
  plt <- if (plot) make_plot("paired", long, paste(after_nm, "-", before_nm), recommended = recommendation, primary = primary, effect = effect,
                              extra = list(group = group)) else NULL
  h0 <- paste0("H0: the mean paired difference (", after_nm, " - ", before_nm, ") equals 0.")
  h0_rank <- paste0("H0: the paired differences (", after_nm, " - ", before_nm, ") are symmetric about 0 (rank test, not a test of the mean).")
  out <- new_testflow("paired", "paired measurements", paste(after_nm, "-", before_nm), id = "row_id", data = df, descriptives = descriptives_numeric(df, c(before_nm, after_nm, "diff")), assumptions = assumption_checks(check_independence_note("Paired observations from the same subjects are assumed by design."), normality, symmetry, outliers), recommended = list(test = recommendation, rationale = if (method == "auto") recommend_rationale(recommendation, normality, alpha = alpha, subject = "the paired differences") else fixed_rationale(method)), primary_test = add_null_hypothesis(safe_tidy_htest(primary, recommendation), if (recommendation == "Paired t-test") h0 else h0_rank), alternative_tests = list(paired_t_test = add_null_hypothesis(safe_tidy_htest(ttest, "Paired t-test"), h0), wilcox = add_null_hypothesis(safe_tidy_htest(wilcox, "Wilcoxon signed-rank test"), h0_rank), sign = add_null_hypothesis(safe_tidy_htest(signs, "Sign test"), "H0: positive and negative paired differences are equally likely.")), effect_size = effect, plot = plt, call = match.call(), subclass = "paired")
  out$interpretation <- make_report(out, alpha)
  out
}
