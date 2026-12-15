#' Numeric descriptive statistics
#' @param data A data frame.
#' @param vars Numeric columns.
#' @param group Optional grouping column.
#' @noRd
.descriptives_numeric_one <- function(data, vars, group_label) {
  .map_dfr(vars, function(v) {
    x <- data[[v]]
    .bt(
      variable = v,
      group = group_label,
      n = sum(!is.na(x)),
      mean = mean(x, na.rm = TRUE),
      sd = stats::sd(x, na.rm = TRUE),
      # as.double(): median()/min()/max() keep the integer type of x
      median = as.double(stats::median(x, na.rm = TRUE)),
      iqr = as.double(stats::IQR(x, na.rm = TRUE)),
      min = if (any(!is.na(x))) as.double(min(x, na.rm = TRUE)) else NA_real_,
      max = if (any(!is.na(x))) as.double(max(x, na.rm = TRUE)) else NA_real_
    )
  })
}

descriptives_numeric <- function(data, vars, group = NULL) {
  vars <- as.character(vars)
  if (is.null(group)) {
    return(.descriptives_numeric_one(data, vars, NA_character_))
  }

  g <- data[[group]]
  # Factor groups (groups, measures, design cells) keep their level order; others are sorted. NA group last.
  lvls <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(as.character(g[!is.na(g)])))
  if (anyNA(g)) lvls <- c(lvls, NA_character_)

  out <- .map_dfr(lvls, function(lv) {
    subset_rows <- if (is.na(lv)) is.na(g) else !is.na(g) & as.character(g) == lv
    .descriptives_numeric_one(data[subset_rows, , drop = FALSE], vars, lv)
  })
  # matches the original dplyr pipeline's column order for the grouped path
  # (group first), which differs from the ungrouped path (variable first).
  out[, c("group", setdiff(names(out), "group"))]
}

#' Categorical descriptive statistics
#' @param data A data frame.
#' @param vars Categorical columns.
#' @noRd
descriptives_categorical <- function(data, vars) {
  vars <- as.character(vars)
  .map_dfr(vars, function(v) {
    tab <- table(data[[v]], useNA = "ifany")
    .bt(
      variable = v,
      level = names(tab),
      n = as.integer(tab),
      percent = as.numeric(tab) / sum(tab) * 100
    )
  })
}

#' Descriptive statistics for numeric variables
#'
#' The summary table used inside every testflow workflow: n, mean, SD,
#' median, IQR, minimum and maximum, optionally by group.
#' @param data A data frame.
#' @param vars Character vector of numeric column names.
#' @param group Optional grouping column name (string).
#' @return A table with one row per variable (and group).
#' @examples
#' descriptivesnumeric(mtcars, c("mpg", "wt"), group = "am")
#' @export
descriptivesnumeric <- function(data, vars, group = NULL) {
  require_columns(data, c(vars, group))
  descriptives_numeric(data, vars, group)
}

#' Frequency table for categorical variables
#'
#' Counts and proportions per level (missing values shown as a level), as
#' used inside testflow workflows.
#' @param data A data frame.
#' @param vars Character vector of categorical column names.
#' @return A table with one row per variable level.
#' @examples
#' descriptivescategorical(mtcars, c("cyl", "gear"))
#' @export
descriptivescategorical <- function(data, vars) {
  require_columns(data, vars)
  descriptives_categorical(data, vars)
}
