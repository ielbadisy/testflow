as_name_quo <- function(x) {
  expr <- substitute(x, parent.frame())
  rlang::as_name(expr)
}

require_columns <- function(data, cols) {
  missing <- setdiff(cols, names(data))
  if (length(missing) > 0) {
    stop("Missing required column(s): ", paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(data)
}

warn_if <- function(cond, message) {
  if (isTRUE(cond)) warning(message, call. = FALSE)
  invisible(cond)
}

drop_missing <- function(data, cols, na.rm = TRUE) {
  require_columns(data, cols)
  if (!na.rm) {
    return(data)
  }
  stats::na.omit(data[, cols, drop = FALSE])
}

assert_two_groups <- function(data, group) {
  # Factor-level order (alphabetical unless data[[group]] is already an
  # ordered factor), matching what stats::t.test/wilcox.test's formula
  # interface uses internally via as.factor(). Using first-appearance order
  # here instead would make effect sizes point the opposite direction from
  # the primary test whenever the data isn't already alphabetized by group.
  groups <- levels(droplevels(as.factor(data[[group]])))
  if (length(groups) != 2) {
    stop("`group` must contain exactly two non-missing groups.", call. = FALSE)
  }
  groups
}

warn_if_two_groups_for_factorial <- function(factor_nms) {
  warn_if(length(factor_nms) < 2, "Factorial ANOVA requires at least two factors; use `testgroups()` for a single-factor design.")
}

warn_if_two_measures_repeated <- function(measure_nms) {
  warn_if(length(measure_nms) == 2, "Two repeated measures are closer to a paired design; consider `testpaired()` if there are only two time points.")
}

warn_if_screening_workflow <- function(workflow) {
  warn_if(workflow %in% c("correlation_matrix", "outliers"), paste0("`", workflow, "` is a screening workflow, not a single hypothesis test."))
}

warn_if_small_correlation_n <- function(df, x_nm, y_nm) {
  cc <- stats::complete.cases(df[[x_nm]], df[[y_nm]])
  warn_if(sum(cc) < 5, "Correlation is based on very few complete observations; results may be unstable.")
}

warn_if_nonbinary <- function(x, label) {
  vals <- unique(stats::na.omit(as.character(x)))
  warn_if(length(vals) > 2, paste0(label, " should be binary for this workflow."))
}

# A t test on data without variation is undefined: return NA so the other tests still run.
NO_VARIATION <- "essentially constant|all observations are identical|cannot compute confidence interval"
try_test <- function(expr) {
  tryCatch(expr, error = function(e) if (grepl(NO_VARIATION, conditionMessage(e))) na_htest() else stop(e))
}

na_htest <- function(statistic = c(t = NA_real_), parameter = c(df = NA_real_), method = "not computed") {
  structure(list(statistic = statistic, parameter = parameter, p.value = NA_real_, conf.int = c(NA_real_, NA_real_),
                 estimate = c(estimate = NA_real_), method = method, data.name = "data"), class = "htest")
}

# TRUE when no group has any variation, so mean tests have no error term.
no_within_variation <- function(y, g) all(tapply(y, g, function(x) length(unique(x)) == 1))

safe_tidy_htest <- function(x, method = NULL) {
  out <- suppressMessages(broom::tidy(x))
  # broom::tidy()/glance() sometimes leave a stray name attribute on numeric
  # columns (e.g. "number of successes", "value", "numdf"), inherited from
  # the underlying htest object's own named vectors (binom.test$statistic,
  # summary.lm()$fstatistic, ...). Strip it so equality checks against
  # independently computed reference values aren't tripped up by a names
  # mismatch on an otherwise-identical numeric value.
  for (col in c("statistic", "parameter", "p.value", "conf.low", "conf.high", "estimate")) {
    if (col %in% names(out)) out[[col]] <- unname(out[[col]])
  }
  out <- standardize_result_columns(out)
  if (!is.null(method)) {
    out$method <- method
  }
  # broom returns a tibble; testflow stores basetables.
  .as_bt(out)
}

add_null_hypothesis <- function(x, h0) {
  x <- standardize_result_columns(x)
  x$null_hypothesis <- h0
  x
}

standardize_result_columns <- function(x) {
  if (is.null(x) || !inherits(x, "data.frame")) return(x)
  if (!"statistic" %in% names(x)) x$statistic <- NA_real_
  if (!"parameter" %in% names(x)) {
    # Welch ANOVA (oneway.test) has two df; broom names them num.df/den.df.
    x$parameter <- if ("num.df" %in% names(x)) unname(x$num.df) else NA_real_
  }
  if (!"p.value" %in% names(x)) x$p.value <- NA_real_
  if (!"conf.low" %in% names(x)) x$conf.low <- NA_real_
  if (!"conf.high" %in% names(x)) x$conf.high <- NA_real_
  if (!"null_hypothesis" %in% names(x)) x$null_hypothesis <- NA_character_
  if (!"effect_size" %in% names(x)) x$effect_size <- NA_real_
  if (!"effect_size_name" %in% names(x)) x$effect_size_name <- NA_character_
  if (!"effect_size_magnitude" %in% names(x)) x$effect_size_magnitude <- NA_character_
  x
}

add_effect_size_result <- function(x, effect_size) {
  x <- standardize_result_columns(x)
  if (!is.null(effect_size) && inherits(effect_size, "data.frame") && nrow(effect_size) > 0) {
    x$effect_size <- effect_size$estimate[1]
    x$effect_size_name <- effect_size$name[1]
    x$effect_size_magnitude <- effect_size$magnitude[1]
  }
  x
}

h0_mean_equal <- function(outcome, group = NULL) {
  if (is.null(group)) {
    paste0("H0: the population mean of ", outcome, " equals the reference value.")
  } else {
    paste0("H0: the population mean of ", outcome, " is equal across levels of ", group, ".")
  }
}

# Rank tests do not test means: their null is an equal (or symmetric) distribution.
h0_rank_equal <- function(outcome, group = NULL) {
  if (is.null(group)) {
    paste0("H0: the distribution of ", outcome, " is symmetric about the reference value (rank test, not a test of the mean).")
  } else {
    paste0("H0: the distribution of ", outcome, " is the same across levels of ", group, " (rank test, not a test of means).")
  }
}

h0_no_association <- function(x, y) {
  paste0("H0: ", x, " and ", y, " are independent.")
}

h0_proportion <- function(outcome, p) {
  paste0("H0: the true proportion of ", outcome, " successes equals ", p, ".")
}

formula_lhs_rhs <- function(expr, rhs_n = 1) {
  is_formula <- inherits(expr, "formula") || (is.call(expr) && identical(expr[[1]], as.name("~")))
  if (!is_formula || length(expr) != 3) {
    stop("Expected a two-sided formula such as outcome ~ group.", call. = FALSE)
  }
  if (!length(all.vars(expr[[2]])) || !length(all.vars(expr[[3]])) || several_terms(expr[[3]])) {
    stop("Formula must contain one outcome and ", rhs_n, " right-hand side variable(s); write arithmetic as I(x / 2).",
         call. = FALSE)
  }
  list(lhs = term_name(expr[[2]]), rhs = term_name(expr[[3]]))
}

# On the right-hand side these operators combine terms; they are not arithmetic.
FORMULA_OPS <- c("+", "-", "*", "/", "^", ":", "|", "%in%")
several_terms <- function(e) {
  while (is.call(e) && identical(e[[1]], as.name("("))) e <- e[[2]]
  is.call(e) && deparse1(e[[1]]) %in% FORMULA_OPS
}

# A formula side that is a call, such as log(y), is evaluated and stored under its own text,
# so the test runs on the transformed values and the output shows the transformation.
term_name <- function(e) if (is.name(e)) as.character(e) else deparse1(e)
eval_term <- function(e, data, env) {
  v <- eval(e, data, env)
  if (NROW(v) != nrow(data) || NCOL(v) > 1) stop("`", term_name(e), "` must give one value per row.", call. = FALSE)
  if (is.matrix(v)) v <- v[, 1]
  if (inherits(v, "AsIs")) oldClass(v) <- setdiff(oldClass(v), "AsIs")
  v
}
eval_terms <- function(formula, data, terms = as.list(formula)[-1]) {
  new <- Filter(is.call, terms)
  vals <- lapply(new, eval_term, data, environment(formula))
  for (i in seq_along(new)) data[[term_name(new[[i]])]] <- vals[[i]]
  data
}

# Replaces the terms that are calls by the names of their evaluated columns.
swap_terms <- function(x, terms) {
  if (any(vapply(terms, identical, NA, x))) return(as.name(term_name(x)))
  if (is.call(x)) for (i in seq_along(x)[-1]) x[[i]] <- swap_terms(x[[i]], terms)
  x
}

capture_pair <- function(outcome, group, rhs_label = "group") {
  expr <- substitute(outcome, parent.frame())
  if (inherits(expr, "formula")) {
    parsed <- formula_lhs_rhs(expr, rhs_n = 1)
    return(list(outcome = parsed$lhs, group = parsed$rhs))
  }
  if (missing(group)) {
    stop("Provide either `outcome` and `", rhs_label, "` columns or a formula like outcome ~ ", rhs_label, ".", call. = FALSE)
  }
  group_expr <- substitute(group, parent.frame())
  list(
    outcome = rlang::as_name(expr),
    group = rlang::as_name(group_expr)
  )
}

# Returns the formula object when `expr` (a literal formula, a formula stored in
# a variable, or as.formula(...)) evaluates to a formula in the caller's
# environment; otherwise returns `expr` unchanged.
tf_formula_arg <- function(expr, env) {
  if (is.symbol(expr) || is.call(expr)) {
    val <- tryCatch(eval(expr, env), error = function(e) NULL)
    if (inherits(val, "formula")) return(val)
  }
  expr
}

# `formula` is NULL when the columns are given separately; eval_terms() then leaves the data as is.
resolve_formula_pair <- function(first_expr, second_expr, third_expr, third_missing, rhs_label = "group") {
  f <- Find(function(e) inherits(e, "formula"), list(first_expr, second_expr))
  if (!is.null(f)) {
    parsed <- formula_lhs_rhs(f, rhs_n = 1)
    return(list(outcome = parsed$lhs, group = parsed$rhs, formula = f))
  }
  if (third_missing) {
    stop("Provide a formula like outcome ~ ", rhs_label, " or provide separate outcome and ", rhs_label, " columns.", call. = FALSE)
  }
  list(
    outcome = rlang::as_name(second_expr),
    group = rlang::as_name(third_expr)
  )
}

# Backtick-quotes column names before they're pasted into a formula string,
# so names with spaces/hyphens (non-syntactic names) don't break
# stats::as.formula()'s str2lang() parse. Backticks around already-syntactic
# names are harmless.
tf_backtick <- function(x) paste0("`", x, "`")

# Builds `outcome ~ group`, backtick-quoting both sides.
tf_formula <- function(outcome, group) {
  stats::as.formula(paste(tf_backtick(outcome), "~", tf_backtick(group)))
}

resolve_data_first_or_formula <- function(first_value, second_value) {
  if (inherits(first_value, "data.frame")) first_value else second_value
}
