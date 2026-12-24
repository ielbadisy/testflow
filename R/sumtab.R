#' Build a compact descriptive summary table
#'
#' Builds a compact table of descriptive summaries using a formula interface.
#' Numeric variables are summarized as mean (SD); median \[Q1, Q3\]; n.
#' Categorical variables are summarized as n (percent).
#'
#' When `p_value = TRUE` and a grouping variable is supplied, `sumtab()`
#' adds a p-value. For numeric variables `method` sets the test: Student
#' t-test, Welch t-test, or Wilcoxon rank-sum test for two groups, and one-way
#' ANOVA, Welch ANOVA, or Kruskal-Wallis test for more than two groups.
#' Categorical variables use a chi-square test unless expected counts fall
#' below `fisher_threshold`, in which case Fisher's exact test is used.
#'
#' @param formula A one-sided formula such as `~ age + sex` or
#'   `~ age + sex | treatment`.
#' @param data A data frame.
#' @param p_value Logical; add a p-value column when a grouping variable is
#'   supplied.
#' @param overall Logical; include an overall summary column.
#' @param digits Number of digits for summary statistics.
#' @param p_digits Number of digits for p-values in the printed table. The
#'   `p.value` column itself is stored unrounded (numeric).
#' @param alpha Significance level used by automatic test selection.
#' @param fisher_threshold Expected-count threshold for Fisher's exact test.
#' @param na.rm Logical; remove missing values before summaries and tests.
#' @param smd Logical; add a numeric `SMD` column (absolute standardised mean
#'   difference, unrounded, printed with 3 decimals, on each variable's first row) when the grouping
#'   variable has exactly two levels. Numeric variables use
#'   \eqn{|\bar x_2 - \bar x_1| / \sqrt{(s_1^2 + s_2^2)/2}}; categorical
#'   variables use the multinomial SMD of Yang and Dalton (2012),
#'   \eqn{\sqrt{T^\top S^{-1} T}}. Both match `tableone::ExtractSmd()`.
#'   Default `FALSE`.
#' @param method Test for the numeric variables. `"welch"` (default, Welch
#'   t-test or Welch ANOVA), `"student"` (Student t-test or one-way ANOVA) or
#'   `"wilcoxon"` (Wilcoxon rank-sum or Kruskal-Wallis) fixes the same test for
#'   every numeric variable. `"auto"` (the default before 1.2.0) picks it per
#'   variable from normality and Levene pre-tests, so the rows of one table can
#'   mix tests of means and rank tests.
#' @return A basetable with one row per numeric variable and one row per
#'   categorical level. The `p.value` and `SMD` columns are numeric (on each
#'   variable's first row, `NA` elsewhere); they are formatted only when
#'   printed (`p_digits` for p, 3 decimals for SMD).
#' @examples
#' dat <- makecardiodata(80, seed = 1)
#' sumtab(~ age + sex | treatment, dat, p_value = TRUE)
#' sumtab(~ age + sex | treatment, dat, p_value = TRUE, method = "wilcoxon")
#' @export
sumtab <- function(
  formula,
  data,
  p_value = FALSE,
  overall = TRUE,
  digits = 1,
  p_digits = 3,
  alpha = 0.05,
  fisher_threshold = 5,
  na.rm = TRUE,
  smd = FALSE,
  method = c("welch", "student", "wilcoxon", "auto")
) {
  method <- match.arg(method)
  parsed <- parse_sumtab_formula(tf_formula_arg(substitute(formula), parent.frame()))
  data <- eval_terms(parsed$formula, data, parsed$terms)
  require_columns(data, c(parsed$vars, parsed$group))
  if (!is.null(parsed$group) && length(unique(stats::na.omit(data[[parsed$group]]))) < 2) {
    warning("`sumtab()` cannot compute automatic p-values when the grouping variable has fewer than two levels.", call. = FALSE)
  }

  group_levels <- sumtab_group_levels(data, parsed$group)
  group_labels <- sumtab_group_labels(data, parsed$group, group_levels)
  if (isTRUE(smd) && length(group_levels) != 2) stop("`smd = TRUE` needs a grouping variable with exactly two levels.", call. = FALSE)
  overall_label <- paste0("Overall (n = ", nrow(data), ")")

  out <- .map_dfr(parsed$vars, function(variable) {
    rows <- if (is.numeric(data[[variable]])) {
      sumtab_numeric_rows(data, variable, parsed$group, group_levels, group_labels, overall, overall_label, digits, na.rm)
    } else {
      sumtab_categorical_rows(data, variable, parsed$group, group_levels, group_labels, overall, overall_label, digits, na.rm)
    }

    if (!is.null(parsed$group) && isTRUE(p_value)) {
      test <- sumtab_auto_test(data, variable, parsed$group, alpha, fisher_threshold, na.rm, method)
      rows$p.value <- c(test$p.value, rep(NA_real_, nrow(rows) - 1))
      rows$test <- c(test$method, rep(NA_character_, nrow(rows) - 1))
    }

    if (isTRUE(smd)) {
      g <- data[[parsed$group]]
      rows$SMD <- c(sumtab_smd(data[[variable]][g == group_levels[1]], data[[variable]][g == group_levels[2]]),
                    rep(NA_real_, nrow(rows) - 1))
    }
    rows
  })

  class(out) <- c("testflow_sumtab", class(out))
  attr(out, "p_digits") <- p_digits
  out
}

#' Print a testflow summary table
#'
#' @description
#' Prints a `sumtab()` result without column truncation, unlike the default
#' table print method, which can hide columns and truncate cell text once
#' the table exceeds the console width.
#'
#' @param x A `testflow_sumtab` object, as returned by [sumtab()].
#' @param ... Unused.
#' @return The input object, invisibly.
#' @export
print.testflow_sumtab <- function(x, ...) {
  d <- as.data.frame(x)
  if (is.numeric(d$p.value)) d$p.value <- format_p(d$p.value, attr(x, "p_digits") %||% 3)
  if (is.numeric(d$SMD)) d$SMD <- ifelse(is.na(d$SMD), NA_character_, formatC(d$SMD, format = "f", digits = 3))
  tf_table(d)
  invisible(x)
}

parse_sumtab_formula <- function(expr) {
  is_formula <- inherits(expr, "formula") || (is.call(expr) && identical(expr[[1]], as.name("~")))
  if (!is_formula || length(expr) != 2) {
    stop("`formula` must be one-sided, for example `~ age + sex | treatment`.", call. = FALSE)
  }

  rhs <- expr[[2]]
  group <- NULL
  vars_expr <- rhs

  if (is.call(rhs) && identical(rhs[[1]], as.name("|"))) {
    vars_expr <- rhs[[2]]
    group <- rhs[[3]]
    if (!length(all.vars(group)) || several_terms(group)) {
      stop("The grouping side of `formula` must contain exactly one variable.", call. = FALSE)
    }
  }

  vars <- as.list(attr(stats::terms(stats::as.formula(call("~", vars_expr))), "variables"))[-1]
  if (length(vars) == 0) {
    stop("`formula` must select at least one summary variable.", call. = FALSE)
  }

  list(vars = vapply(vars, term_name, ""), group = if (!is.null(group)) term_name(group), formula = expr,
       terms = c(vars, group))
}

sumtab_group_levels <- function(data, group) {
  if (is.null(group)) {
    return(character())
  }

  x <- data[[group]]
  if (is.factor(x)) {
    return(as.character(levels(droplevels(x[!is.na(x)]))))
  }

  as.character(unique(stats::na.omit(x)))
}

sumtab_group_labels <- function(data, group, group_levels) {
  if (is.null(group)) {
    return(stats::setNames(character(), character()))
  }

  counts <- stats::setNames(
    vapply(group_levels, function(level) sum(data[[group]] == level, na.rm = TRUE), integer(1)),
    group_levels
  )
  stats::setNames(paste0(names(counts), " (n = ", counts, ")"), names(counts))
}

sumtab_numeric_rows <- function(data, variable, group, group_levels, group_labels, overall, overall_label, digits, na.rm) {
  cells <- list()
  if (isTRUE(overall)) {
    cells[[overall_label]] <- sumtab_numeric_cell(data[[variable]], digits, na.rm)
  }
  for (level in group_levels) {
    cells[[group_labels[[level]]]] <- sumtab_numeric_cell(data[[variable]][data[[group]] == level], digits, na.rm)
  }

  .as_bt(cbind(
    .bt(variable = variable, level = NA_character_),
    .bt_row(cells)
  ))
}

sumtab_categorical_rows <- function(data, variable, group, group_levels, group_labels, overall, overall_label, digits, na.rm) {
  levels <- sumtab_variable_levels(data[[variable]], na.rm)

  .map_dfr(levels, function(level) {
    cells <- list()
    if (isTRUE(overall)) {
      cells[[overall_label]] <- sumtab_categorical_cell(data[[variable]], level, digits, na.rm)
    }
    for (group_level in group_levels) {
      cells[[group_labels[[group_level]]]] <- sumtab_categorical_cell(data[[variable]][data[[group]] == group_level], level, digits, na.rm)
    }

    .as_bt(cbind(
      .bt(variable = variable, level = level),
      .bt_row(cells)
    ))
  })
}

sumtab_variable_levels <- function(x, na.rm) {
  if (isTRUE(na.rm)) {
    x <- x[!is.na(x)]
  }
  if (is.factor(x)) {
    return(as.character(levels(droplevels(x))))
  }
  as.character(unique(x))
}

sumtab_numeric_cell <- function(x, digits, na.rm) {
  if (isTRUE(na.rm)) {
    x <- x[!is.na(x)]
  }
  n <- length(x)
  if (n == 0) {
    return("0")
  }

  paste0(
    format_stat(mean(x), digits),
    " (",
    format_stat(stats::sd(x), digits),
    "); ",
    format_stat(stats::median(x), digits),
    " [",
    format_stat(stats::quantile(x, 0.25, names = FALSE), digits),
    ", ",
    format_stat(stats::quantile(x, 0.75, names = FALSE), digits),
    "]; n=",
    n
  )
}

sumtab_categorical_cell <- function(x, level, digits, na.rm) {
  if (isTRUE(na.rm)) {
    x <- x[!is.na(x)]
  }
  n_total <- length(x)
  n <- sum(as.character(x) == level, na.rm = TRUE)
  pct <- if (n_total == 0) NA_real_ else n / n_total * 100
  paste0(n, " (", format_stat(pct, digits), "%)")
}

sumtab_auto_test <- function(data, variable, group, alpha, fisher_threshold, na.rm, method = "auto") {
  df <- drop_missing(data, c(variable, group), na.rm = na.rm)
  df[[group]] <- as.factor(df[[group]])
  n_groups <- length(unique(df[[group]]))

  if (n_groups < 2) {
    return(list(p.value = NA_real_, method = NA_character_))
  }

  if (is.numeric(df[[variable]])) {
    if (n_groups == 2) {
      return(sumtab_numeric_two_group_test(df, variable, group, alpha, method))
    }
    return(sumtab_numeric_multi_group_test(df, variable, group, alpha, method))
  }

  sumtab_categorical_test(df, variable, group, fisher_threshold)
}

sumtab_numeric_two_group_test <- function(data, variable, group, alpha, method = "auto") {
  recommendation <- switch(
    method,
    auto = recommend_two_groups(check_normality(data, variable, group, alpha), check_variance_homogeneity(data, variable, group, alpha)),
    welch = "Welch t-test", student = "Student independent t-test", wilcoxon = "Wilcoxon rank-sum test"
  )
  formula <- tf_formula(variable, group)

  test <- switch(
    recommendation,
    "Student independent t-test" = try_test(stats::t.test(formula, data = data, var.equal = TRUE)),
    "Welch t-test" = try_test(stats::t.test(formula, data = data, var.equal = FALSE)),
    "Wilcoxon rank-sum test" = stats::wilcox.test(formula, data = data, exact = FALSE)
  )

  list(p.value = test$p.value, method = recommendation)
}

sumtab_numeric_multi_group_test <- function(data, variable, group, alpha, method = "auto") {
  recommendation <- switch(
    method,
    auto = recommend_groups(check_normality(data, variable, group, alpha), check_variance_homogeneity(data, variable, group, alpha)),
    welch = "Welch ANOVA", student = "One-way ANOVA", wilcoxon = "Kruskal-Wallis test"
  )
  formula <- tf_formula(variable, group)

  p <- switch(
    recommendation,
    "One-way ANOVA" = if (no_within_variation(data[[variable]], data[[group]])) NA_real_ else
      stats::anova(stats::aov(formula, data = data))[["Pr(>F)"]][1],
    "Welch ANOVA" = stats::oneway.test(formula, data = data, var.equal = FALSE)$p.value,
    "Kruskal-Wallis test" = stats::kruskal.test(formula, data = data)$p.value
  )

  list(p.value = p, method = recommendation)
}

sumtab_categorical_test <- function(data, variable, group, fisher_threshold) {
  tab <- table(data[[variable]], data[[group]])
  chi <- suppressWarnings(stats::chisq.test(tab, correct = FALSE))

  if (any(chi$expected < fisher_threshold)) {
    fisher <- tryCatch(stats::fisher.test(tab), error = function(e) e)
    if (!inherits(fisher, "error")) {
      return(list(p.value = fisher$p.value, method = "Fisher exact test"))
    }
    warning(
      "`", variable, "` has too many levels for an exact Fisher test (",
      conditionMessage(fisher), "); falling back to the chi-square test of ",
      "independence despite small expected counts. Interpret with caution, ",
      "or collapse rare levels before calling `sumtab()`.",
      call. = FALSE
    )
  }

  list(p.value = chi$p.value, method = "Chi-square test of independence")
}

# Absolute SMD between two groups: pooled-SD for numeric, Yang-Dalton (2012) multinomial for categorical.
# Weights act on the means (proportions) only; the denominator keeps the unweighted variances.
sumtab_smd <- function(x1, x2, w1 = rep(1, length(x1)), w2 = rep(1, length(x2))) {
  w1 <- w1[!is.na(x1)]; w2 <- w2[!is.na(x2)]; x1 <- x1[!is.na(x1)]; x2 <- x2[!is.na(x2)]
  if (is.numeric(x1)) {
    d <- abs(stats::weighted.mean(x2, w2) - stats::weighted.mean(x1, w1))
    return(if (d == 0) 0 else d / sqrt((stats::var(x1) + stats::var(x2)) / 2))
  }
  lv <- union(sort(unique(as.character(x1))), sort(unique(as.character(x2))))
  if (is.factor(x1)) lv <- levels(droplevels(factor(c(as.character(x1), as.character(x2)), levels(x1))))
  if (length(lv) < 2) return(0)
  prop <- function(x, w) vapply(lv[-1], function(l) sum(w[x == l]) / sum(w), 0)
  p1 <- prop(x1, rep(1, length(x1))); p2 <- prop(x2, rep(1, length(x2)))
  S <- -(outer(p1, p1) + outer(p2, p2)) / 2
  diag(S) <- (p1 * (1 - p1) + p2 * (1 - p2)) / 2
  d <- prop(x2, w2) - prop(x1, w1)
  # Singular S: the groups share no level, so the difference has no finite scale.
  if (rcond(S) < 1e-14) return(if (all(d == 0)) 0 else Inf)
  sqrt(drop(t(d) %*% solve(S) %*% d))
}
