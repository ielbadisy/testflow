#' Compare a numeric outcome between two independent groups
#' @param formula A formula such as `outcome ~ group`, or a data frame when using pipe/data-first style.
#' @param data A data frame, or an outcome column when using data-first style.
#' @param group Two-level grouping column. Optional when using formula style.
#' @param alternative Alternative hypothesis, for the first factor level
#'   against the second: `"greater"` means larger values in the first level.
#'   With a one-sided alternative the stated null is one-sided too, for
#'   example "H0: mean(a) <= mean(b)" or "theta <= 0.5".
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param method Primary test. `"welch"` (default), `"student"`,
#'   `"wilcoxon"` or `"brunnermunzel"` fixes it;
#'   the pre-tests are still reported as descriptive checks. `"auto"` (the
#'   default before 1.1.15) picks the test from the normality and Levene
#'   pre-tests. The
#'   `"auto"` choice can switch from a test of means to a rank test, which
#'   answers a different question. `"auto"` never picks Brunner-Munzel.
#'
#' @details
#' `method = "brunnermunzel"` tests whether one group tends to have larger
#' values, H0: theta = 0.5 with `theta = P(X1 > X2) + P(X1 = X2) / 2` and X1
#' from the first factor level. Unlike the Wilcoxon test it does not assume
#' equal spread or shape under H0. With mid-ranks \eqn{R}{R} in the pooled
#' sample and \eqn{R^{(i)}}{Ri} within group i, the variance of the estimate is
#' \eqn{s_1^2 / n_1 + s_2^2 / n_2}{s1^2/n1 + s2^2/n2}, where
#' \eqn{s_i^2}{si^2} is the variance of
#' \eqn{(R - R^{(i)}) / n_{j}}{(R - Ri)/nj} in group i (j is the other group).
#' The statistic is compared with a t distribution with Satterthwaite degrees
#' of freedom, and the confidence interval for theta uses the same t quantile,
#' cut at 0 and 1. The result is `NA` when the two groups do not overlap at
#' all, because the variance estimate is then 0. Its stored plot shows the
#' data with the group medians and gives theta with its CI in the subtitle,
#' not group means.
#' @references Brunner E, Munzel U (2000). The nonparametric Behrens-Fisher
#' problem: asymptotic theory and a small-sample approximation. *Biometrical
#' Journal*, 42, 17-25.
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
#' `theta = P(X1 > X2) + P(X1 = X2) / 2`, with a DeLong CI for theta. For the
#' Brunner-Munzel test theta comes first, with the t interval of the test. The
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
  method = c("welch", "auto", "student", "wilcoxon", "brunnermunzel")
) {
  alternative <- match.arg(alternative)
  method <- match.arg(method)
  vars <- resolve_formula_pair(tf_formula_arg(substitute(formula), parent.frame()), tf_formula_arg(substitute(data), parent.frame()), substitute(group), missing(group))
  outcome_nm <- vars$outcome
  group_nm <- vars$group
  data_obj <- eval_terms(vars$formula, resolve_data_first_or_formula(formula, data))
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
    wilcoxon = "Wilcoxon rank-sum test",
    brunnermunzel = "Brunner-Munzel test"
  )
  rationale <- if (method == "auto") recommend_rationale(recommendation, normality, levene, alpha) else fixed_rationale(method)
  formula <- tf_formula(outcome_nm, group_nm)

  student <- try_test(stats::t.test(formula, data = df, var.equal = TRUE, alternative = alternative))
  welch <- try_test(stats::t.test(formula, data = df, var.equal = FALSE, alternative = alternative))
  wilcox <- stats::wilcox.test(formula, data = df, alternative = alternative, exact = FALSE)
  bm <- brunner_munzel(df, outcome_nm, group_nm, alternative)
  primary <- switch(
    recommendation,
    "Student independent t-test" = student,
    "Welch t-test" = welch,
    "Wilcoxon rank-sum test" = wilcox,
    "Brunner-Munzel test" = bm
  )
  effect <- switch(
    recommendation,
    "Wilcoxon rank-sum test" = rank_biserial_two_groups(df, outcome_nm, group_nm),
    "Brunner-Munzel test" = rank_biserial_two_groups(df, outcome_nm, group_nm, quantile = function(p) stats::qt(p, bm$parameter))[2:1, ],
    cohens_d_independent(df, outcome_nm, group_nm)
  )
  lv <- levels(df[[group_nm]])
  h0 <- h0_two("mean", outcome_nm, group_nm, lv, alternative)
  h0_rank <- h0_two("rank", outcome_nm, group_nm, lv, alternative)
  h0_bm <- h0_two("theta", outcome_nm, group_nm, lv, alternative)
  primary_tidy <- add_null_hypothesis(safe_tidy_htest(primary, recommendation),
                                      switch(recommendation, "Wilcoxon rank-sum test" = h0_rank, "Brunner-Munzel test" = h0_bm, h0))
  plt <- if (!plot) NULL else if (recommendation == "Brunner-Munzel test") plot_brunner_munzel(df, outcome_nm, group_nm, bm) else
    make_plot("two_groups", df, outcome_nm, group_nm, recommendation, primary, effect)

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
      wilcox = add_null_hypothesis(safe_tidy_htest(wilcox, "Wilcoxon rank-sum test"), h0_rank),
      brunner_munzel = add_null_hypothesis(safe_tidy_htest(bm, "Brunner-Munzel test"), h0_bm)
    ),
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "two_groups"
  )
  x$interpretation <- make_report(x, alpha)
  if (recommendation == "Wilcoxon rank-sum test") {
    x$interpretation <- paste0(
      x$interpretation, " W is the Mann-Whitney U of ", lv[1], ": the number of (", lv[1], ", ", lv[2],
      ") pairs in which ", lv[1], " has the larger ", outcome_nm, " (ties count 1/2)."
    )
  }
  if (recommendation == "Brunner-Munzel test") x$interpretation <- paste0(
    x$interpretation, " Values above 0.5 mean that ", lv[1], " tends to have larger ", outcome_nm, " than ", lv[2], ", the reference group."
  )
  x
}

# Null hypothesis text, one-sided when `alternative` is: first level vs second level.
h0_two <- function(kind, outcome, group, lv, alternative) {
  rel <- c(two.sided = "=", greater = "<=", less = ">=")[[alternative]]
  th <- paste0("P(", lv[1], " > ", lv[2], ") + P(", lv[1], " = ", lv[2], ")/2")
  if (alternative == "two.sided") return(switch(kind, mean = h0_mean_equal(outcome, group),
    rank = h0_rank_equal(outcome, group),
    theta = paste0("H0: neither group tends to have larger ", outcome, ", ", th, " = 0.5.")))
  dir <- if (alternative == "greater") "larger" else "smaller"
  switch(kind,
    mean = paste0("H0: mean(", lv[1], ") ", rel, " mean(", lv[2], ") for ", outcome, "."),
    rank = paste0("H0: ", outcome, " does not tend to be ", dir, " in ", lv[1], " than in ", lv[2],
                  " (rank test, not a test of means)."),
    theta = paste0("H0: ", lv[1], " does not tend to have ", dir, " ", outcome, ", ", th, " ", rel, " 0.5."))
}

# Brunner-Munzel display: the data with group medians, and the estimand theta with its CI in the subtitle.
plot_brunner_munzel <- function(df, outcome, group, bm) {
  g <- factor(df[[group]], lvls(df[[group]]))
  md <- data.frame(g = factor(levels(g), levels(g)), y = vapply(split(df[[outcome]], g), stats::median, 0))
  names(md)[1] <- group
  ci <- bm$conf.int; lev <- format(100 * attr(ci, "conf.level")); lv <- levels(g)
  ggplot2::ggplot(df, ggplot2::aes(x = .data[[group]], y = .data[[outcome]])) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.45, colour = TFCOL[["line"]], fill = NA) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 1),
                        colour = TFCOL[["pt"]], alpha = 0.6, size = 1.3) +
    ggplot2::geom_point(ggplot2::aes(y = .data$y), data = md, colour = TFCOL[["a1"]], size = 3, shape = 18,
                        position = ggplot2::position_nudge(x = 0.32)) +
    ggplot2::labs(subtitle = paste0("Brunner-Munzel test, ", pstr(bm$p.value), "\ntheta = ", format_stat(bm$estimate),
                                    " (", lev, "% CI ", format_stat(ci[1]), " to ", format_stat(ci[2]), ")"),
                  caption = paste0("theta = P(", lv[1], " > ", lv[2], ") + ties/2; 0.5: neither group tends to be larger.\n",
                                   "Blue: group median; boxes: quartiles."), x = group, y = outcome) +
    tftheme()
}

# Brunner-Munzel test, H0: theta = P(X1 > X2) + P(X1 = X2)/2 = 0.5, X1 from the first level.
brunner_munzel <- function(data, outcome, group, alternative = "two.sided", level = 0.95) {
  s <- split(data[[outcome]], data[[group]]); s <- lapply(s, function(v) v[!is.na(v)])
  n <- lengths(s)
  r <- split(rank(unlist(s, use.names = FALSE)), rep(1:2, n))
  v <- mapply(function(all, own, other) stats::var(all - rank(own)) / other^2, r, s, rev(n)) / n
  theta <- (mean(r[[1]]) - (n[[1]] + 1) / 2) / n[[2]]
  if (anyNA(v) || sum(v) == 0) return(na_htest())
  se <- sqrt(sum(v)); df <- sum(v)^2 / sum(v^2 / (n - 1)); t <- (theta - 0.5) / se
  q <- stats::qt(if (alternative == "two.sided") (1 + level) / 2 else level, df) * se
  ci <- switch(alternative, two.sided = theta + c(-q, q), less = c(0, theta + q), greater = c(theta - q, 1))
  p <- switch(alternative, two.sided = 2 * stats::pt(-abs(t), df), less = stats::pt(t, df), greater = stats::pt(-t, df))
  structure(list(statistic = c(t = t), parameter = c(df = df), p.value = p, conf.int = structure(pmin(1, pmax(0, ci)), conf.level = level),
                 estimate = c(theta = theta), null.value = c(theta = 0.5), alternative = alternative,
                 method = "Brunner-Munzel test", data.name = paste(outcome, "by", group)), class = "htest")
}
