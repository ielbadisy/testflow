#' Detect numeric outliers
#' @param formula Numeric columns to screen for outliers.
#' @param data A data frame.
#' @param group Optional grouping column. IQR fences (and Mahalanobis
#'   distances) are then computed within each group.
#' @param method `"iqr"` (default, Tukey fences per variable),
#'   `"mahalanobis"` (multivariate distance, needs two or more variables) or
#'   `"both"`.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @return A `testflow` object with class `testflow_outliers`. The object is a
#' list containing the cleaned data, numeric descriptives, screening
#' assumptions, selected outlier-screening method, flagged IQR and/or
#' Mahalanobis rows, outlier-count summary, optional `ggplot`, original call,
#' and report text. This is a screening workflow, not a single hypothesis test.
#' @details
#' A value is an IQR outlier when it lies below \eqn{Q_1 - 1.5\,IQR} or above
#' \eqn{Q_3 + 1.5\,IQR} (extreme beyond \eqn{3\,IQR}); a row is a Mahalanobis
#' outlier when its squared distance from the mean exceeds the 0.975
#' quantile of \eqn{\chi^2_p}, with \eqn{p} variables. With `group`, quartiles,
#' means and covariances are those of the row's group.
#'
#' The `row` column of `$alternative_tests$iqr` and
#' `$alternative_tests$mahalanobis` is the row number in `data`, so flags
#' map back to the data (grouped or not). The primary result
#' (`$primary_test$statistic`, printed as "flagged rows") counts distinct
#' rows flagged by any of the chosen methods; `$primary_test$values` is the
#' number of flagged IQR values (a row can be flagged on several variables)
#' and `$primary_test$mahalanobis` the number of Mahalanobis-flagged rows.
#'
#' Warnings are given only when the screen is limited: Mahalanobis
#' requested with a single variable, or a group with fewer than four values
#' (quartiles then rest on too few points).
#' @export
testoutliers <- function(formula, data, group = NULL, method = c("iqr", "mahalanobis", "both"), plot = TRUE, na.rm = TRUE) {
  method <- match.arg(method)
  vars <- tidyselect_names(data, {{ formula }})
  group_nm <- if (missing(group) || is.null(substitute(group))) NULL else rlang::as_name(rlang::ensym(group))
  warn_if(method != "iqr" && length(vars) < 2, paste0(
    "Mahalanobis outlier screening requires at least two numeric variables", if (method == "both") "; only IQR flags are reported", "."))
  cols <- c(vars, group_nm)
  # Original row numbers of the rows kept, so flags refer to `data`.
  rows <- seq_len(nrow(data)); if (na.rm) rows <- rows[stats::complete.cases(as.data.frame(data)[cols])]
  df <- drop_missing(data, cols, na.rm = na.rm)
  if (!is.null(group_nm)) {
    ng <- table(df[[group_nm]], useNA = "ifany")
    warn_if(any(ng < 4), paste0("Some groups of ", group_nm, " have fewer than four rows; their IQR fences are unstable."))
  }
  iqr <- if (method %in% c("iqr", "both")) iqr_outliers(df, vars, group_nm, rows) else NULL
  mahal <- if (method %in% c("mahalanobis", "both") && length(vars) > 1) mahalanobis_outliers(df, vars, group_nm, rows) else NULL
  assumptions <- if (method == "iqr") {
    assumption_checks(assumption_check("Numeric variable", "acceptable", "IQR outlier detection is univariate and does not require normality."), assumption_check("Skewness sensitivity", "warning", "Interpret IQR outliers with care when the distribution is strongly skewed."))
  } else {
    assumption_checks(assumption_check("Complete cases", "acceptable", "Mahalanobis distance uses complete cases only."), assumption_check("Approximate multivariate normality", "warning", "Mahalanobis screening is more stable when the variables are roughly multivariate normal."), assumption_check("Invertible covariance matrix", "acceptable", "The covariance matrix must be invertible."))
  }
  method_label <- c(iqr = "IQR outlier detection", mahalanobis = "Mahalanobis outlier detection",
                    both = "IQR and Mahalanobis outlier detection")[[method]]
  iqr_rows <- unique(iqr$row[iqr$is_outlier %in% TRUE]); mahal_rows <- mahal$row[mahal$is_outlier %in% TRUE]
  flagged <- sort(unique(c(iqr_rows, mahal_rows)))
  primary <- .bt(method = method_label, statistic = length(flagged), parameter = NA_real_, p.value = NA_real_,
                 values = if (!is.null(iqr)) sum(iqr$is_outlier, na.rm = TRUE), iqr_rows = if (!is.null(iqr)) length(iqr_rows),
                 mahalanobis = if (!is.null(mahal)) length(mahal_rows))
  plt <- if (plot) outliers_plot(df, vars, group_nm, rows, iqr, mahal_rows) else NULL
  out <- new_testflow("outliers", "outlier screening", paste(vars, collapse = ", "), group_nm, data = df, descriptives = descriptives_numeric(df, vars, group_nm), assumptions = assumptions, recommended = list(test = method_label), primary_test = primary, alternative_tests = list(iqr = iqr, mahalanobis = mahal, flagged_rows = flagged), effect_size = .bt(name = "Outlier count", estimate = primary$statistic[1], magnitude = NA_character_), plot = plt, call = match.call(), subclass = "outliers")
  n <- length(flagged)
  out$interpretation <- paste0("The outlier workflow flagged ", format_count(n), " distinct ", ifelse(n == 1, "row", "rows"),
    " for review", if (!is.null(group_nm)) paste0(" (fences within levels of ", group_nm, ")"), ": ", paste(c(
      if (!is.null(iqr)) paste0(format_count(primary$values), " ", ifelse(primary$values == 1, "value", "values"),
                                " beyond the IQR fences in ", format_count(length(iqr_rows)), " ", ifelse(length(iqr_rows) == 1, "row", "rows")),
      if (!is.null(mahal)) paste0(format_count(length(mahal_rows)), " ", ifelse(length(mahal_rows) == 1, "row", "rows"),
                                  " beyond the Mahalanobis cut-off")), collapse = "; "), ".")
  out
}

# Points by variable (and group), coloured by their own IQR flag; Mahalanobis-flagged rows drawn as triangles.
outliers_plot <- function(df, vars, group, rows, iqr, mahal_rows) {
  long <- data.frame(row = rep(rows, length(vars)), variable = factor(rep(vars, each = nrow(df)), vars),
                     value = unlist(lapply(vars, function(v) as.numeric(df[[v]])), use.names = FALSE),
                     g = if (is.null(group)) "" else rep(as.character(df[[group]]), length(vars)))
  long$is_outlier <- if (is.null(iqr)) NA else
    iqr$is_outlier[match(paste(long$row, long$variable), paste(iqr$row, iqr$variable))]
  long$mahal <- long$row %in% mahal_rows
  fences <- if (is.null(group)) iqr_fences(df, vars) else .map_dfr(split(seq_len(nrow(df)), df[[group]]), function(i) {
    f <- iqr_fences(df[i, , drop = FALSE], vars); f$g <- as.character(df[[group]][i[1]]); f })
  fences <- as.data.frame(fences); fences$variable <- factor(fences$variable, vars)
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$g, y = .data$value))
  p <- if (is.null(group)) {
    p + ggplot2::geom_hline(data = fences, ggplot2::aes(yintercept = .data$lower_fence), linetype = "dashed", color = TFCOL[["a2"]]) +
      ggplot2::geom_hline(data = fences, ggplot2::aes(yintercept = .data$upper_fence), linetype = "dashed", color = TFCOL[["a2"]])
  } else {
    # Group-specific fences: one dashed segment per group and variable.
    p + ggplot2::geom_errorbar(data = fences, ggplot2::aes(x = .data$g, ymin = .data$lower_fence, ymax = .data$lower_fence),
                               inherit.aes = FALSE, width = 0.6, linetype = "dashed", colour = TFCOL[["a2"]]) +
      ggplot2::geom_errorbar(data = fences, ggplot2::aes(x = .data$g, ymin = .data$upper_fence, ymax = .data$upper_fence),
                             inherit.aes = FALSE, width = 0.6, linetype = "dashed", colour = TFCOL[["a2"]])
  }
  p + ggplot2::geom_boxplot(fill = "grey92", color = "grey30", width = 0.38, outlier.shape = NA) +
    ggplot2::geom_jitter(ggplot2::aes(color = .data$is_outlier, shape = .data$mahal), width = 0.08, height = 0, alpha = 0.7,
                         size = 1.6, na.rm = TRUE) +
    ggplot2::scale_color_manual(values = c(`FALSE` = "grey55", `TRUE` = TFCOL[["a2"]]), breaks = c(FALSE, TRUE),
                                labels = c("inside fence", "IQR outlier"), na.value = "grey55", na.translate = FALSE) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), breaks = TRUE, labels = "Mahalanobis outlier") +
    ggplot2::facet_wrap(~variable, scales = "free_y", nrow = 1) +
    ggplot2::labs(subtitle = paste0("Dashed lines mark Q1 - 1.5 x IQR and Q3 + 1.5 x IQR",
                                    if (!is.null(group)) paste0(" within each level of ", group)),
                  x = group, y = NULL, color = NULL, shape = NULL) +
    tftheme() +
    ggplot2::theme(axis.text.x = if (is.null(group)) ggplot2::element_blank() else ggplot2::element_text(),
                   panel.grid.major.x = ggplot2::element_blank())
}

iqr_fences <- function(data, vars) {
  .map_dfr(vars, function(v) {
    q1 <- stats::quantile(data[[v]], 0.25, na.rm = TRUE, names = FALSE)
    q3 <- stats::quantile(data[[v]], 0.75, na.rm = TRUE, names = FALSE)
    i <- q3 - q1
    .bt(variable = v, lower_fence = q1 - 1.5 * i, upper_fence = q3 + 1.5 * i)
  })
}

# Rows of `data` within each level of `group` (all rows without group; NA group is its own level).
group_rows <- function(data, group) {
  if (is.null(group)) return(list(seq_len(nrow(data))))
  g <- data[[group]]; lv <- sort(unique(g[!is.na(g)]))
  c(lapply(lv, function(l) which(!is.na(g) & g == l)), if (anyNA(g)) list(which(is.na(g))))
}

iqr_outliers <- function(data, vars, group = NULL, rows = seq_len(nrow(data))) {
  .map_dfr(group_rows(data, group), function(i) {
    res <- .map_dfr(vars, function(v) {
      x <- data[[v]][i]
      q <- stats::quantile(x, c(0.25, 0.75), na.rm = TRUE, names = FALSE); r <- q[2] - q[1]
      .bt(row = rows[i], variable = v, value = x, is_outlier = x < q[1] - 1.5 * r | x > q[2] + 1.5 * r,
          is_extreme = x < q[1] - 3 * r | x > q[2] + 3 * r)
    })
    if (is.null(group)) return(res)
    res[[group]] <- data[[group]][i[1]]
    res[, c(group, setdiff(names(res), group)), drop = FALSE]
  })
}

mahalanobis_outliers <- function(data, vars, group = NULL, rows = seq_len(nrow(data))) {
  cutoff <- stats::qchisq(0.975, df = length(vars))
  .map_dfr(group_rows(data, group), function(i) {
    x <- as.matrix(data[i, vars, drop = FALSE]); cc <- stats::complete.cases(x); x <- x[cc, , drop = FALSE]
    d <- stats::mahalanobis(x, colMeans(x), stats::cov(x))
    res <- .bt(row = rows[i][cc], distance = d, cutoff = cutoff, is_outlier = d > cutoff)
    if (is.null(group)) return(res)
    res[[group]] <- data[[group]][i[1]]
    res[, c(group, setdiff(names(res), group)), drop = FALSE]
  })
}
