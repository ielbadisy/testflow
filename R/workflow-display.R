# Per-workflow console-display metadata, keyed by x$workflow. Centralizing
# this here means print.testflow()/print.summary.testflow() get a
# workflow-specific title, field labels, and (where one exists) a per-term/
# per-metric results table without threading new parameters through every
# new_testflow() call site in R/test_*.R.
workflow_display <- list(
  two_groups = list(title = "Two Independent Groups"),
  paired = list(title = "Paired Measurements"),
  groups = list(
    title = "More Than Two Independent Groups",
    table = "posthoc", table_label = "Post-hoc comparisons"
  ),
  factorial = list(
    title = "Factorial ANOVA",
    table = "anova_table", table_label = "ANOVA table"
  ),
  repeated = list(
    title = "Repeated Measures",
    table = "posthoc", table_label = "Post-hoc comparisons"
  ),
  categorical = list(
    title = "Categorical Association",
    table = "effect_measures", table_label = "Effect measures (2 x 2)"
  ),
  paired_categorical = list(
    title = "Paired Categorical Measurements",
    table = "discordant_pairs", table_label = "Discordant pairs"
  ),
  repeated_categorical = list(
    title = "Repeated Categorical Measurements",
    table = "posthoc", table_label = "Pairwise McNemar"
  ),
  one_sample = list(title = "One-Sample Test"),
  proportion = list(title = "One-Sample Proportion"),
  multinomial = list(
    title = "Multinomial Goodness of Fit",
    table = "posthoc", table_label = "Pairwise category checks"
  ),
  correlation = list(
    title = "Correlation",
    table = "correlation_table", table_label = "Method comparison"
  ),
  correlation_matrix = list(
    title = "Correlation Matrix",
    table = "correlation_table", table_label = "Pairwise correlations"
  ),
  outliers = list(title = "Outlier Screening"),
  balance = list(
    title = "Covariate Balance",
    outcome_label = "Covariates", group_label = "Group",
    table = "balance_table", table_label = "Standardised mean differences", digits = 3,
    extra = c(ess = "Effective sample size")
  ),
  propensity = list(
    title = "Treatment Effect After a Propensity Score",
    outcome_label = "Outcome", group_label = "Treatment",
    table = "variance_table", table_label = "The same effect under each standard error", digits = 3,
    extra = c(balance_table = "Balance after adjustment", ess = "Effective sample size")
  ),
  linear_regression = list(
    title = "Linear Regression",
    outcome_label = "Outcome", group_label = "Predictors",
    table = "coefficients", table_label = "Coefficients"
  ),
  logistic_regression = list(
    title = "Logistic Regression",
    outcome_label = "Outcome", group_label = "Predictors",
    table = "odds_ratios", table_label = "Odds ratios"
  ),
  survival = list(
    title = "Kaplan-Meier / Log-Rank",
    outcome_label = "Time", group_label = "Group",
    table = "cox", table_label = "Companion hazard ratio"
  ),
  cox = list(
    title = "Cox Proportional Hazards Regression",
    outcome_label = "Time", group_label = "Predictors",
    table = "hazard_ratios", table_label = "Hazard ratios"
  ),
  diagnostic = list(
    title = "Diagnostic Test Accuracy",
    outcome_label = "Test", group_label = "Reference",
    table = "diagnostic_table", table_label = "Diagnostic accuracy",
    extra = c(targets = "Target tests (one-sided exact binomial)")
  ),
  roc = list(
    title = "ROC Curve",
    outcome_label = "Predictor", group_label = "Outcome",
    table = "optimal_threshold", table_label = "Optimal threshold (Youden's J)"
  ),
  roccompare = list(
    title = "Paired ROC Comparison",
    outcome_label = "Predictors", group_label = "Outcome",
    table = "auc_table", table_label = "AUCs (DeLong)"
  ),
  agreement = list(
    title = "Inter-Rater Agreement",
    outcome_label = "Rater 1", group_label = "Rater 2",
    table = "agreement_table", table_label = "Agreement table"
  ),
  blandaltman = list(
    title = "Bland-Altman Agreement",
    outcome_label = "Method 1", group_label = "Method 2",
    table = "limits_table", table_label = "Bias and limits of agreement"
  ),
  equivalence = list(
    title = "Equivalence / Non-Inferiority (TOST)",
    table = "one_sided", table_label = "One-sided tests"
  ),
  bioequivalence = list(
    title = "Average Bioequivalence (TOST)",
    group_label = "Treatment",
    table = "one_sided", table_label = "One-sided tests"
  ),
  icc = list(
    title = "Intraclass Correlation",
    table = "icc_table", table_label = "ICC comparison"
  ),
  bootstrap = list(
    title = "Bootstrap Confidence Interval",
    table = "intervals", table_label = "Bootstrap intervals"
  ),
  permutation = list(title = "Permutation Test"),
  trend = list(
    title = "Test for Trend",
    outcome_label = "Outcome", group_label = "Ordered exposure",
    table = "trend_table", table_label = "Trend and departure from trend"
  ),
  stratified = list(
    title = "Stratified 2 x 2 Analysis (Cochran-Mantel-Haenszel)",
    outcome_label = "Outcome", group_label = "Exposure",
    table = "stratum_or", table_label = "Stratum-specific odds ratios"
  ),
  paired_diagnostic = list(
    title = "Paired Diagnostic Accuracy",
    outcome_label = "Tests", group_label = "Reference",
    table = "comparison", table_label = "Test 2 minus test 1 (McNemar within disease groups)"
  ),
  ordinal_regression = list(
    title = "Ordinal Logistic Regression (Proportional Odds)",
    outcome_label = "Outcome", group_label = "Predictors",
    table = "odds_ratios", table_label = "Cumulative odds ratios"
  ),
  multinomial_regression = list(
    title = "Multinomial Logistic Regression",
    outcome_label = "Outcome", group_label = "Predictors",
    table = "relative_risk_ratios", table_label = "Relative risk ratios"
  )
)

# Resolves display metadata for a testflow object: title, outcome/group
# field labels, and (when the registered field is already a data.frame,
# or a base table/matrix that can be tidied into one) a results table to
# print. testgroups()/testdunn() store their post hoc as a list whose
# `table` element is the tidy table; anything that is not a data frame,
# table or matrix resolves table_data to NULL and is skipped by the caller.
workflow_meta <- function(x) {
  meta <- workflow_display[[x$workflow]]
  outcome_label <- meta$outcome_label %||% "Outcome"
  group_label <- meta$group_label %||% "Group"
  table_field <- meta$table
  table_data <- NULL
  if (!is.null(table_field)) {
    raw <- if (!identical(table_field, "posthoc")) x$alternative_tests[[table_field]] else
      if (is.data.frame(x$posthoc)) x$posthoc else x$posthoc$table
    if (is.data.frame(raw)) {
      table_data <- raw
    } else if (is.table(raw) || is.matrix(raw)) {
      # as.data.frame(as.table(...)) always names its columns "Var1"/"Var2"/
      # "Freq", which is meaningless in printed output; relabel using the
      # same outcome/group labels already resolved for this workflow.
      table_data <- as.data.frame(as.table(raw))
      names(table_data) <- c(outcome_label, group_label, "n")
      table_data$n <- as.integer(table_data$n)
    }
  }
  list(
    title = meta$title %||% x$design %||% "Statistical test workflow",
    outcome_label = outcome_label,
    group_label = group_label,
    table_data = table_data,
    table_label = meta$table_label,
    digits = meta$digits %||% 2,
    # Further tables printed after the main one when present (e.g. diagnostic targets).
    extra = Filter(is.data.frame, lapply(stats::setNames(names(meta$extra), meta$extra), function(f) x$alternative_tests[[f]]))
  )
}
