#' Check covariate balance between two groups
#'
#' @description
#' Standardised mean differences (SMD) of the covariates between two groups,
#' before and, when `weights` are given, after weighting or matching.
#'
#' @details
#' Balance is a property of the sample, not a hypothesis about a population, so
#' no p-value is given: it would depend on the sample size as much as on the
#' imbalance. Weights come from the user (inverse probability of treatment,
#' overlap, matching, ...); `testbalance()` does not fit the propensity score.
#'
#' The SMD of a numeric covariate is
#' \eqn{|\bar x_2 - \bar x_1| / \sqrt{(s_1^2 + s_2^2)/2}}; a factor, character
#' or logical covariate uses the multinomial SMD of Yang and Dalton (2012), one
#' value for all its levels. The weighted SMD replaces the means (proportions)
#' by weighted ones and keeps the unweighted variances in the denominator, so
#' that a change reflects the means only (Stuart, 2010).
#'
#' The variance ratio (second group over first) is given for numeric covariates
#' with more than two values; values between 0.5 and 2 are usually accepted.
#' The effective sample size is \eqn{(\sum w)^2 / \sum w^2} in each group.
#'
#' Each covariate uses its own non-missing rows, as in [sumtab()]. Rows with a
#' missing group or weight are left out.
#'
#' @param formula A formula `group ~ x1 + x2`. Transformations such as
#'   `I(x1^2)` or `I(x1 * x2)` are allowed; `group ~ .` takes all other columns
#'   (then keep the weights outside `data`).
#' @param data A data frame.
#' @param weights Optional non-negative weights: a column of `data` (bare name
#'   or string) or a numeric vector with one value per row. Use 0 for unmatched
#'   rows.
#' @param threshold Largest SMD accepted as balanced (default 0.1).
#' @param plot Logical; include a ggplot object (love plot).
#' @return A `testflow` object with class `testflow_balance`. `$primary_test`
#'   holds the largest SMD (`statistic`), its `variable` and the number of
#'   covariates above the threshold (`n_above`), after weighting when `weights`
#'   are given. `$alternative_tests$balance_table` has one row per covariate and
#'   `$alternative_tests$ess` the effective sample size of each group.
#' @references
#' Stuart EA (2010). Matching methods for causal inference: a review and a look
#' forward. *Statistical Science*, 25(1), 1-21. \doi{10.1214/09-STS313}
#'
#' Yang D, Dalton JE (2012). A unified approach to measuring the effect size
#' between two groups using SAS. *SAS Global Forum 2012*, paper 335.
#' @seealso [sumtab()] for a descriptive table with unweighted SMDs.
#' @examples
#' cardio <- makecardiodata(300)
#' cardio$treated <- cardio$treatment != levels(factor(cardio$treatment))[1]
#' testbalance(treated ~ age + sex + sbp_baseline, data = cardio)
#'
#' # Inverse probability of treatment weights (average treatment effect)
#' ps <- fitted(glm(treated ~ age + sex + sbp_baseline, binomial, cardio))
#' cardio$w <- ifelse(cardio$treated, 1 / ps, 1 / (1 - ps))
#' x <- testbalance(treated ~ age + sex + sbp_baseline, data = cardio, weights = w)
#' x
#' plot(x)
#' @export
testbalance <- function(formula, data, weights = NULL, threshold = 0.1, plot = TRUE) {
  data <- as.data.frame(data)
  w <- eval(substitute(weights), data, parent.frame())
  if (is.character(w) && length(w) == 1) { require_columns(data, w); w <- data[[w]] }
  weighted <- !is.null(w)
  if (!weighted) w <- rep(1, nrow(data))
  if (!is.numeric(w) || length(w) != nrow(data) || any(w < 0 | is.infinite(w), na.rm = TRUE))
    stop("`weights` must be finite, non-negative numbers, one per row of `data`.", call. = FALSE)
  if (!inherits(formula, "formula") || length(formula) != 3 || !length(all.vars(formula[[2]])))
    stop("Expected a formula such as group ~ x1 + x2.", call. = FALSE)
  group_nm <- term_name(formula[[2]])
  require_columns(data, c(all.vars(formula[[2]])[is.name(formula[[2]])], setdiff(all.vars(formula[[3]]), ".")))
  tt <- stats::terms(formula, data = data)
  if (!length(attr(tt, "term.labels"))) stop("`formula` needs at least one covariate.", call. = FALSE)
  if (any(attr(tt, "order") > 1)) stop("Write interactions as a product, e.g. I(x1 * x2).", call. = FALSE)

  data <- eval_terms(formula, data, list(formula[[2]]))
  keep <- !is.na(data[[group_nm]]) & !is.na(w)
  df <- droplevels(data[keep, , drop = FALSE]); w <- w[keep]
  lv <- assert_two_groups(df, group_nm)
  g2 <- as.character(df[[group_nm]]) == lv[2]
  if (!sum(w[g2]) || !sum(w[!g2])) stop("Each group needs at least one positive weight.", call. = FALSE)
  labs <- attr(tt, "term.labels")
  X <- lapply(stats::setNames(labs, gsub("`", "", labs)), function(l) {
    x <- eval(str2lang(l), df, environment(formula))
    if (NCOL(x) > 1 || length(x) != nrow(df)) stop("Covariate ", l, " must give one value per row.", call. = FALSE)
    if (inherits(x, "AsIs")) unclass(x) else x
  })

  tab <- .map_dfr(names(X), function(v) balance_row(v, X[[v]], g2, w, weighted))
  smd <- if (weighted) tab$smd_weighted else tab$smd
  vr <- if (weighted) tab$var_ratio_weighted else tab$var_ratio
  tab$balanced <- smd <= threshold
  ess <- .map_dfr(lv, function(l) {
    wl <- w[(l == lv[2]) == g2]
    .bt(group = l, n = length(wl), ess = sum(wl)^2 / sum(wl^2), max_weight = max(wl))
  })
  top <- which.max(smd); nmis <- sum(vapply(X, anyNA, NA)); off <- names(X)[!is.na(vr) & (vr < 0.5 | vr > 2)]
  method <- paste0("Standardised mean differences", if (weighted) " after weighting")
  primary <- .bt(method = method, statistic = smd[top], parameter = NA_real_, p.value = NA_real_,
                 variable = tab$variable[top], n_above = sum(!tab$balanced), n_covariates = nrow(tab), threshold = threshold)
  checks <- assumption_checks(
    assumption_check("Missing values", if (nmis) "warning" else "acceptable", if (nmis)
      paste0(nmis, " covariate(s) have missing values; each SMD uses the available rows.") else "No missing covariate values."),
    assumption_check("Variance ratios", if (all(is.na(vr))) "not checked" else if (length(off)) "warning" else "acceptable",
      if (all(is.na(vr))) "No numeric covariate with more than two values." else if (length(off))
        paste0("Outside 0.5 to 2: ", paste(off, collapse = ", "), ".") else "All between 0.5 and 2."),
    assumption_check("Unmeasured confounding", "not checked", "Balance on these covariates says nothing about unmeasured ones."))
  out <- new_testflow("balance", "covariate balance", paste(names(X), collapse = ", "), group_nm, data = df,
    descriptives = ess, assumptions = checks,
    recommended = list(test = method, rationale = "Balance describes this sample, so no p-value is given."),
    primary_test = primary, alternative_tests = list(balance_table = tab, ess = ess),
    plot = if (plot) balance_plot(tab, threshold, weighted, group_nm), call = match.call())
  say <- function(s) paste0(sum(s > threshold), " of ", length(s), " covariates had an SMD above ", threshold, " (largest ",
                            format_stat(max(s), 3), ", ", tab$variable[which.max(s)], ")")
  out$interpretation <- if (!weighted) paste0("Between levels of ", group_nm, ", ", say(tab$smd), ".") else
    paste0("Between levels of ", group_nm, ", ", say(tab$smd), " before weighting and ", say(tab$smd_weighted),
           " after weighting. The effective sample size was ",
           paste0(format_stat(ess$ess, 1), " of ", ess$n, " (", group_nm, " = ", ess$group, ")", collapse = " and "), ".")
  out
}

balance_row <- function(v, x, g2, w, weighted) {
  ok <- !is.na(x); x <- x[ok]; g2 <- g2[ok]; w <- w[ok]
  if (!sum(w[g2]) || !sum(w[!g2])) stop("Covariate ", v, " has no usable value in one group.", call. = FALSE)
  num <- is.numeric(x); manyval <- num && length(unique(x)) > 2
  vr <- function(w) if (manyval) wvar(x[g2], w[g2]) / wvar(x[!g2], w[!g2]) else NA_real_
  .bt(variable = v, type = if (num) "numeric" else "categorical",
      smd = sumtab_smd(x[!g2], x[g2]), smd_weighted = if (weighted) sumtab_smd(x[!g2], x[g2], w[!g2], w[g2]),
      var_ratio = vr(rep(1, length(x))), var_ratio_weighted = if (weighted) vr(w))
}

# Unbiased variance under reliability weights; equals var() when the weights are equal.
wvar <- function(x, w) sum(w * (x - stats::weighted.mean(x, w))^2) * sum(w) / (sum(w)^2 - sum(w^2))

# Love plot: covariates ordered by their unweighted SMD.
balance_plot <- function(tab, threshold, weighted, group) {
  ord <- tab$variable[order(tab$smd)]; st <- c("unweighted", "weighted")
  long <- data.frame(variable = factor(rep(tab$variable, 1 + weighted), ord), smd = c(tab$smd, tab$smd_weighted),
                     sample = factor(rep(st[seq_len(1 + weighted)], each = nrow(tab)), st))
  ggplot2::ggplot(long, ggplot2::aes(.data$smd, .data$variable, colour = .data$sample, shape = .data$sample)) +
    ggplot2::geom_vline(xintercept = 0, colour = TFCOL[["line"]]) +
    ggplot2::geom_vline(xintercept = threshold, linetype = "dashed", colour = TFCOL[["a2"]]) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_colour_manual(values = c(unweighted = TFCOL[["pt"]], weighted = TFCOL[["a1"]])) +
    ggplot2::scale_shape_manual(values = c(unweighted = 1, weighted = 16)) +
    ggplot2::labs(x = "Absolute standardised mean difference", y = NULL, colour = NULL, shape = NULL,
                  subtitle = paste0("Balance between levels of ", group, "; dashed line: threshold ", threshold)) +
    tftheme() + ggplot2::theme(legend.position = if (weighted) "right" else "none")
}
