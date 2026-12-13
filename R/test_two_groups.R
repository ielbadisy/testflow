#' Compare a numeric outcome between two independent groups
#' @param formula A formula such as `outcome ~ group`, or a data frame when using pipe/data-first style.
#' @param data A data frame, or an outcome column when using data-first style.
#' @param group Two-level grouping column. Optional when using formula style.
#' @param alternative Alternative hypothesis.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param method Primary test. `"welch"` (default), `"student"` or
#'   `"wilcoxon"` fixes it in advance, as a pre-specified analysis plan would;
#'   the pre-tests are still reported as descriptive checks. `"auto"` (the
#'   default before 1.1.15) picks the test from the normality and Levene
#'   pre-tests. The
#'   `"auto"` choice can switch from a test of means to a rank test, which
#'   answers a different question.
#' @return A `testflow` object with class `testflow_two_groups`. The object is
#' a list containing the cleaned data, descriptive statistics by group,
#' assumption checks, recommended test, primary test result with null
#' hypothesis, alternative test results, effect size, optional `ggplot`,
#' original call, and report text.
#'
#' `$effect_size` has columns `name`, `estimate`, `magnitude`, `conf.low`,
#' `conf.high` (95% CI) and `comparison` (first level vs second level; positive
#' values mean larger outcomes in the first level). For t tests its rows are
#' Cohen's d and Hedges' g (exact small-sample factor), both with noncentral t
#' CIs. For the Wilcoxon test they are the rank-biserial correlation
#' r = 2 theta - 1 and the probability of superiority
#' `theta = P(X1 > X2) + P(X1 = X2) / 2`, with a DeLong CI for theta. The
#' Wilcoxon statistic W is the Mann-Whitney U of the first factor level.
#' @export
testtwogroups <- function(
  formula,
  data,
  group = NULL,
  alternative = c("two.sided", "less", "greater"),
  alpha = 0.05,
  plot = TRUE,
  na.rm = TRUE,
  method = c("welch", "auto", "student", "wilcoxon")
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  vars <- resolve_formula_pair(tf_formula_arg(substitute(formula), parent.frame()), tf_formula_arg(substitute(data), parent.frame()), substitute(group), missing(group))
  outcome_nm <- vars$outcome
  group_nm <- vars$group
  data_obj <- resolve_data_first_or_formula(formula, data)
  df <- drop_missing(data_obj, c(outcome_nm, group_nm), na.rm = na.rm)
  df[[group_nm]] <- as.factor(df[[group_nm]])
  assert_two_groups(df, group_nm)

  normality <- check_normality(df, outcome_nm, group_nm, alpha)
  levene <- check_variance_homogeneity(df, outcome_nm, group_nm, alpha)
  f_test <- check_variance_two_groups(df, outcome_nm, group_nm, alpha)
  outliers <- check_outliers(df[[outcome_nm]])
  independence <- check_independence_note()
  recommendation <- switch(
    method,
    auto = recommend_two_groups(normality, levene),
    welch = "Welch t-test",
    student = "Student independent t-test",
    wilcoxon = "Wilcoxon rank-sum test"
  )
  rationale <- if (method == "auto") recommend_rationale(recommendation, normality, levene, alpha) else fixed_rationale(method)
  formula <- tf_formula(outcome_nm, group_nm)

  student <- try_test(stats::t.test(formula, data = df, var.equal = TRUE, alternative = alternative))
  welch <- try_test(stats::t.test(formula, data = df, var.equal = FALSE, alternative = alternative))
  wilcox <- stats::wilcox.test(formula, data = df, alternative = alternative, exact = FALSE)
  primary <- switch(
    recommendation,
    "Student independent t-test" = student,
    "Welch t-test" = welch,
    "Wilcoxon rank-sum test" = wilcox
  )
  effect <- if (recommendation == "Wilcoxon rank-sum test") rank_biserial_two_groups(df, outcome_nm, group_nm) else cohens_d_independent(df, outcome_nm, group_nm)
  h0 <- h0_mean_equal(outcome_nm, group_nm); h0_rank <- h0_rank_equal(outcome_nm, group_nm)
  primary_tidy <- add_null_hypothesis(safe_tidy_htest(primary, recommendation),
                                      if (recommendation == "Wilcoxon rank-sum test") h0_rank else h0)
  plt <- if (plot) make_plot("two_groups", df, outcome_nm, group_nm, recommendation, primary, effect) else NULL

  x <- new_testflow(
    workflow = "two_groups",
    design = "two independent groups",
    outcome = outcome_nm,
    group = group_nm,
    data = df,
    descriptives = descriptives_numeric(df, outcome_nm, group_nm),
    assumptions = assumption_checks(independence, normality, levene, outliers, f_test),
    recommended = list(test = recommendation, rationale = rationale),
    primary_test = primary_tidy,
    alternative_tests = list(
      student_t_test = add_null_hypothesis(safe_tidy_htest(student, "Student independent t-test"), h0),
      welch_t_test = add_null_hypothesis(safe_tidy_htest(welch, "Welch t-test"), h0),
      wilcox = add_null_hypothesis(safe_tidy_htest(wilcox, "Wilcoxon rank-sum test"), h0_rank)
    ),
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "two_groups"
  )
  x$interpretation <- make_report(x, alpha)
  if (recommendation == "Wilcoxon rank-sum test") {
    lv <- levels(df[[group_nm]])
    x$interpretation <- paste0(
      x$interpretation, " W is the Mann-Whitney U of ", lv[1], ": the number of (", lv[1], ", ", lv[2],
      ") pairs in which ", lv[1], " has the larger ", outcome_nm, " (ties count 1/2)."
    )
  }
  x
}
