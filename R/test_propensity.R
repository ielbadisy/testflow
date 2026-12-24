#' Test a treatment effect after a propensity score
#'
#' @description
#' Fits a propensity score, adjusts the treatment comparison by weighting,
#' matching or stratification, and tests the treatment effect with the
#' standard error that matches the adjustment. The naive standard errors that
#' are often used instead are reported next to it, with balance and overlap
#' checks.
#'
#' @details
#' The propensity score is the probability of the second level of the
#' treatment, fitted by logistic regression on the right-hand side of `ps`.
#' A numeric vector of scores can be given instead (for example from a
#' machine-learning model); the standard error then treats the scores as known.
#'
#' **Weighting.** Each arm is weighted to the target population of the
#' estimand: \eqn{1/e} and \eqn{1/(1-e)} for the average treatment effect
#' (`"ATE"`), \eqn{1} and \eqn{e/(1-e)} for the effect in the treated
#' (`"ATT"`), \eqn{1-e} and \eqn{e} for the effect in the overlap population
#' (`"ATO"`, overlap weights). Arm means are normalised weighted means. Their
#' standard error comes from M-estimation: the score equations of the
#' logistic model are stacked with those of the two means, so the uncertainty
#' of the estimated propensity score is carried into the test (Lunceford and
#' Davidian, 2004). For comparison, `$alternative_tests$variance_table` also
#' gives the robust standard error that treats the weights as known, and the
#' model-based standard error of a weighted regression, which treats the
#' weights as frequencies and should not be used.
#'
#' **Matching.** Treated units are matched 1:1, without replacement, to the
#' nearest control on the logit of the propensity score, in decreasing order
#' of the score, within `caliper` standard deviations of the logit (Austin,
#' 2011). The estimand is the effect in the matched treated. The matched pairs
#' are not independent of each other's arm, so the test uses the pair as the
#' unit (paired analysis, equivalent to a cluster-robust standard error with
#' pairs as clusters; Abadie and Spiess, 2022). The unpaired test that ignores
#' the matching is shown for comparison.
#'
#' **Stratification.** Units are split into `strata` groups of equal size on
#' the propensity score. The arm means of each stratum are averaged with
#' stratum weights (stratum size for `"ATE"`, number treated for `"ATT"`), and
#' the variance is the weighted sum of the within-stratum variances.
#'
#' **Outcomes.** A numeric outcome gives a difference in means. A binary
#' outcome (logical, 0/1 or a two-level factor, second level = event) gives
#' a risk difference, a risk ratio or an odds ratio (`effect`); ratios are
#' tested on the log scale by the delta method. A `Surv(time, status)` outcome
#' gives a marginal hazard ratio from a weighted Cox model with a robust
#' (weights known) standard error, a Cox model with pairs as clusters after
#' matching, or a Cox model stratified on the propensity strata. For hazard
#' ratios after weighting, treating the weights as known is conservative for
#' the ATE but need not be for the ATT.
#'
#' All tests are large-sample z tests. No adjustment for the propensity score
#' protects against confounders that are not in the model.
#'
#' @param formula A formula `outcome ~ treatment`, where the outcome is
#'   numeric, binary or `Surv(time, status)` and the treatment has two levels
#'   (the second is the treated arm).
#' @param data A data frame.
#' @param ps The propensity score model as a formula, `~ x1 + x2` or
#'   `treatment ~ x1 + x2` (the left-hand side is ignored; `~ .` takes every
#'   column except the outcome and the treatment), or a numeric vector of
#'   scores in (0, 1), one per row of `data`.
#' @param method `"weighting"` (default), `"matching"` or `"stratification"`.
#' @param estimand `"ATE"`, `"ATT"` or `"ATO"`. Defaults to `"ATE"`, or
#'   `"ATT"` for matching, which supports only `"ATT"`; stratification
#'   supports `"ATE"` and `"ATT"`.
#' @param effect For a binary outcome: `"difference"` (risk difference,
#'   default), `"ratio"` (risk ratio) or `"oddsratio"`.
#' @param caliper Matching caliper in standard deviations of the logit of the
#'   propensity score (default 0.2); `Inf` for none.
#' @param strata Number of propensity score strata (default 5).
#' @param conf.level Confidence level (default 0.95).
#' @param plot Logical; include a ggplot object of the propensity score
#'   distributions.
#' @return A `testflow` object with class `testflow_propensity`.
#'   `$primary_test` holds the estimate, its confidence interval, the z
#'   statistic and the p-value. `$alternative_tests` holds `variance_table`
#'   (the same effect under each variance choice), `balance_table` and `ess`
#'   (from [testbalance()], when `ps` is a formula), `ps` (one score per used
#'   row) and, for stratification, `strata_table`.
#' @references
#' Abadie A, Spiess J (2022). Robust post-matching inference. *Journal of the
#' American Statistical Association*, 117(538), 983-995.
#' \doi{10.1080/01621459.2020.1840383}
#'
#' Austin PC (2011). Optimal caliper widths for propensity-score matching when
#' estimating differences in means and differences in proportions in
#' observational studies. *Pharmaceutical Statistics*, 10(2), 150-161.
#' \doi{10.1002/pst.433}
#'
#' Li F, Morgan KL, Zaslavsky AM (2018). Balancing covariates via propensity
#' score weighting. *Journal of the American Statistical Association*,
#' 113(521), 390-400. \doi{10.1080/01621459.2016.1260466}
#'
#' Lunceford JK, Davidian M (2004). Stratification and weighting via the
#' propensity score in estimation of causal treatment effects: a comparative
#' study. *Statistics in Medicine*, 23(19), 2937-2960. \doi{10.1002/sim.1903}
#' @seealso [testbalance()] for balance alone.
#' @examples
#' cardio <- makecardiodata(400)
#' cardio$treated <- cardio$treatment != levels(factor(cardio$treatment))[1]
#' testpropensity(sbp_6m ~ treated, cardio, ps = ~ age + sex + smoker + diabetes + sbp_baseline)
#' testpropensity(controlled_6m ~ treated, cardio, ps = ~ age + sex + smoker + diabetes + sbp_baseline,
#'                method = "matching", effect = "ratio")
#' @export
testpropensity <- function(formula, data, ps, method = c("weighting", "matching", "stratification"),
                           estimand = NULL, effect = c("difference", "ratio", "oddsratio"), caliper = 0.2,
                           strata = 5, conf.level = 0.95, plot = TRUE) {
  method <- match.arg(method); effect <- match.arg(effect)
  estimand <- toupper(estimand %||% if (method == "matching") "ATT" else "ATE")
  allowed <- PS_ESTIMANDS[[method]]
  if (!estimand %in% allowed)
    stop("`estimand` for ", method, " must be ", paste(dQuote(allowed, FALSE), collapse = " or "), ".", call. = FALSE)
  data <- as.data.frame(data)
  if (!inherits(formula, "formula") || length(formula) != 3 || !length(all.vars(formula[[3]])) ||
      several_terms(formula[[3]]))
    stop("Expected a formula such as outcome ~ treatment.", call. = FALSE)
  trt <- term_name(formula[[3]]); lhs <- formula[[2]]; raw <- intersect(all.vars(formula), names(data))
  surv <- is.call(lhs) && sub("^survival::", "", deparse1(lhs[[1]])) == "Surv"
  ycols <- if (surv) all.vars(lhs) else term_name(lhs)
  data <- eval_terms(formula, data, c(if (!surv) lhs, formula[[3]]))
  require_columns(data, c(ycols, trt))

  if (inherits(ps, "formula")) {
    rhs <- ps[[length(ps)]]
    cov <- data[setdiff(names(data), c(raw, ycols, trt))]
    tt <- stats::terms(stats::reformulate(deparse1(rhs)), data = cov)
    xcols <- intersect(all.vars(stats::delete.response(tt)), names(cov))
    require_columns(data, setdiff(all.vars(rhs), "."))
    keep <- stats::complete.cases(data[c(ycols, trt, xcols)])
  } else {
    if (!is.numeric(ps) || length(ps) != nrow(data) || any(ps <= 0 | ps >= 1, na.rm = TRUE))
      stop("`ps` must be a formula or a vector of scores in (0, 1), one per row of `data`.", call. = FALSE)
    tt <- NULL; keep <- stats::complete.cases(data[c(ycols, trt)]) & !is.na(ps)
  }
  df <- droplevels(data[keep, , drop = FALSE]); ndrop <- sum(!keep)
  lv <- assert_two_groups(df, trt); z <- as.numeric(as.character(df[[trt]]) == lv[2])

  y <- if (surv) eval(lhs, df, environment(formula)) else df[[ycols]]
  binary <- !surv && (is.logical(y) || ((is.factor(y) || is.character(y)) && length(unique(y)) == 2) ||
                        (is.numeric(y) && all(y %in% 0:1)))
  if (binary) y <- if (is.factor(y) || is.character(y)) as.numeric(y == levels(factor(y))[2]) else as.numeric(y)
  if (!surv && !binary && !is.numeric(y)) stop("The outcome must be numeric, binary or Surv(time, status).", call. = FALSE)
  if (effect != "difference" && !binary) stop("`effect` = \"", effect, "\" needs a binary outcome.", call. = FALSE)
  if (surv) effect <- "hr"

  if (!is.null(tt)) {
    X <- stats::model.matrix(tt, df)
    fit <- suppressWarnings(stats::glm.fit(X, z, family = stats::binomial()))
    e <- fit$fitted.values; conv <- fit$converged
  } else { X <- NULL; e <- ps[keep]; conv <- TRUE }

  q <- stats::qnorm(1 - (1 - conf.level) / 2)
  un <- if (surv) cox_contrast(survival::coxph(y ~ z), q) else
    contrast_mu(c(mean(y[z == 1]), mean(y[z == 0])), diag(c(stats::var(y[z == 1]) / sum(z),
                                                            stats::var(y[z == 0]) / sum(1 - z))), effect, q)
  res <- switch(method,
    weighting = ps_weighting(y, z, e, X, PS_WEIGHTS[[estimand]], effect, surv, q),
    matching = ps_matching(y, z, e, caliper, effect, surv, q),
    stratification = ps_strata(y, z, e, strata, estimand, effect, surv, q))
  vt <- .rbind_rows(res$table, cbind(.bt(variance = "Unadjusted comparison"), un))

  bal <- if (!is.null(tt)) {
    labs <- attr(tt, "term.labels")[attr(tt, "order") == 1]
    if (length(labs)) testbalance(stats::reformulate(labs, response = as.name(trt)), df, weights = res$w, plot = FALSE)
  }
  maxsmd <- if (!is.null(bal)) bal$primary_test$statistic else NA_real_
  outside <- sum(z == 1 & e > max(e[z == 0])) + sum(z == 0 & e < min(e[z == 1]))
  extreme <- sum(e < 0.01 | e > 0.99)
  checks <- assumption_checks(
    assumption_check("Propensity score model", if (conv) "acceptable" else "warning", if (is.null(X))
      "Scores supplied by the user; the standard error treats them as known." else if (conv)
        paste0("Logistic model converged; ", ncol(X) - 1, " term(s).") else
        "Logistic model did not converge (separation?): scores near 0 or 1."),
    assumption_check("Overlap", if (outside || extreme) "warning" else "acceptable", paste0(
      outside, " unit(s) outside the common support; ", extreme, " score(s) below 0.01 or above 0.99 (range ",
      format_stat(min(e), 3), " to ", format_stat(max(e), 3), ").")),
    assumption_check("Balance after adjustment", if (is.na(maxsmd)) "not checked" else if (maxsmd > 0.1) "warning"
      else "acceptable", if (is.na(maxsmd)) "No covariates to check." else paste0("Largest SMD ",
      format_stat(maxsmd, 3), " (", bal$primary_test$variable, "); threshold 0.1.")),
    res$check,
    assumption_check("Missing values", if (ndrop) "warning" else "acceptable", if (ndrop)
      paste0(ndrop, " row(s) with missing values left out (complete cases).") else "No missing values."),
    assumption_check("Unmeasured confounding", "not checked",
      "The adjustment removes confounding by the modelled covariates only."))

  pop <- c(ATE = "the whole population", ATT = "the treated", ATO = "the overlap population")[[estimand]]
  if (method == "matching") pop <- "the matched treated"
  elab <- switch(effect, hr = "hazard ratio", ratio = "risk ratio", oddsratio = "odds ratio",
                 difference = if (binary) "risk difference" else "difference in means")
  null <- if (effect == "difference") 0 else 1
  prim <- cbind(.bt(method = res$method, estimand = estimand, effect_label = elab), res$table[1, -1],
                .bt(statistic.label = "z", conf.level = conf.level, null_hypothesis = paste0(
                  "H0: ", trt, " has no average effect on ", deparse1(lhs), " in ", pop, " (", elab, " = ", null, ").")))
  ess <- if (!is.null(bal)) bal$alternative_tests$ess
  out <- new_testflow("propensity", "treatment effect after propensity score", deparse1(lhs), trt, data = df,
    descriptives = ess, assumptions = checks,
    recommended = list(test = res$method, rationale = res$rationale),
    primary_test = prim,
    alternative_tests = Filter(Negate(is.null), list(variance_table = vt, balance_table =
      if (!is.null(bal)) bal$alternative_tests$balance_table, ess = ess, ps = e, strata_table = res$strata)),
    plot = if (plot) ps_plot(e, factor(df[[trt]], lv), trt), call = match.call())
  p <- prim$p.value
  out$interpretation <- paste0(res$method, " estimated the ", elab, " of ", deparse1(lhs), " (", lv[2], " vs ", lv[1],
    ") in ", pop, " at ", format_stat(prim$estimate, 3), " (", format(100 * conf.level), "% CI ",
    format_stat(prim$conf.low, 3), " to ", format_stat(prim$conf.high, 3), "; z = ", format_stat(prim$statistic, 2),
    ", ", pstr(p), "). ", res$note, if (!is.na(maxsmd)) paste0(" The largest SMD after adjustment was ",
    format_stat(maxsmd, 3), "."))
  out
}

PS_ESTIMANDS <- list(weighting = c("ATE", "ATT", "ATO"), matching = "ATT", stratification = c("ATE", "ATT"))

# Arm weights as functions of the score e, with their derivatives in e (for the M-estimation sandwich).
PS_WEIGHTS <- list(
  ATE = list(name = "Inverse probability weighting", w1 = function(e) 1 / e, w0 = function(e) 1 / (1 - e),
             d1 = function(e) -1 / e^2, d0 = function(e) 1 / (1 - e)^2),
  ATT = list(name = "Weighting by the odds", w1 = function(e) 0 * e + 1, w0 = function(e) e / (1 - e),
             d1 = function(e) 0 * e, d0 = function(e) 1 / (1 - e)^2),
  ATO = list(name = "Overlap weighting", w1 = function(e) 1 - e, w0 = function(e) e,
             d1 = function(e) 0 * e - 1, d0 = function(e) 0 * e + 1))

# Effect from the arm means mu = c(treated, control) and their covariance V; ratios on the log scale.
contrast_mu <- function(mu, V, effect, q) {
  g <- switch(effect, difference = mu[1] - mu[2], ratio = log(mu[1] / mu[2]),
              oddsratio = stats::qlogis(mu[1]) - stats::qlogis(mu[2]))
  D <- switch(effect, difference = c(1, -1), ratio = c(1, -1) / mu, oddsratio = c(1, -1) / (mu * (1 - mu)))
  ci_row(g, sqrt(drop(D %*% V %*% D)), q, effect != "difference")
}

cox_contrast <- function(fit, q, robust = TRUE) {
  v <- if (robust && !is.null(fit$naive.var)) fit$var else fit$naive.var %||% fit$var
  ci_row(unname(stats::coef(fit)[1]), sqrt(v[1, 1]), q, TRUE)
}

ci_row <- function(g, se, q, log) {
  b <- if (log) exp else identity
  .bt(estimate = b(g), std.error = se, conf.low = b(g - q * se), conf.high = b(g + q * se), statistic = g / se,
      p.value = 2 * stats::pnorm(-abs(g / se)))
}

vrow <- function(label, x) cbind(.bt(variance = label), x)

# Sandwich for (beta, mu1, mu0) from stacked estimating equations; X = NULL treats the scores as known.
ipw_vcov <- function(y, z, e, X, wf, m) {
  w1 <- z * wf$w1(e); w0 <- (1 - z) * wf$w0(e); r1 <- w1 * (y - m[1]); r0 <- w0 * (y - m[2])
  if (is.null(X)) return(diag(c(sum(r1^2) / sum(w1)^2, sum(r0^2) / sum(w0)^2)))
  h <- e * (1 - e); p <- ncol(X); i <- p + 1:2
  A <- matrix(0, p + 2, p + 2)
  A[1:p, 1:p] <- crossprod(X * h, X)
  A[i[1], 1:p] <- -colSums(X * (z * (y - m[1]) * wf$d1(e) * h))
  A[i[2], 1:p] <- -colSums(X * ((1 - z) * (y - m[2]) * wf$d0(e) * h))
  A[i[1], i[1]] <- sum(w1); A[i[2], i[2]] <- sum(w0)
  Ai <- solve(A)
  (Ai %*% crossprod(cbind(X * (z - e), r1, r0)) %*% t(Ai))[i, i]
}

ps_weighting <- function(y, z, e, X, wf, effect, surv, q) {
  w <- ifelse(z == 1, wf$w1(e), wf$w0(e))
  big <- max(tapply(w, z, function(v) max(v) / sum(v)))
  check <- assumption_check("Extreme weights", if (big > 0.1) "warning" else "acceptable", paste0(
    "Largest weight carries ", format_stat(100 * big, 1), "% of its arm's total weight."))
  if (surv) {
    fit <- survival::coxph(y ~ z, weights = w, robust = TRUE)
    tab <- .rbind_rows(vrow("Robust, weights treated as known", cox_contrast(fit, q)),
                 vrow("Model-based weighted Cox (naive)", cox_contrast(fit, q, FALSE)))
    return(list(method = paste0(wf$name, ", weighted Cox model"), table = tab, w = w, check = check,
                rationale = "Robust standard error; treating the weights as known is conservative for the ATE.",
                note = "The standard error is robust but treats the weights as known."))
  }
  m <- c(stats::weighted.mean(y[z == 1], w[z == 1]), stats::weighted.mean(y[z == 0], w[z == 0]))
  s2 <- sum(w * (y - ifelse(z == 1, m[1], m[2]))^2) / (length(y) - 2)
  tab <- .rbind_rows(
    if (!is.null(X)) vrow("M-estimation, propensity score estimated", contrast_mu(m, ipw_vcov(y, z, e, X, wf, m),
                                                                                   effect, q)),
    vrow("Robust, weights treated as known", contrast_mu(m, ipw_vcov(y, z, e, NULL, wf, m), effect, q)),
    vrow("Model-based weighted regression (naive)", contrast_mu(m, diag(s2 / c(sum(w[z == 1]), sum(w[z == 0]))),
                                                              effect, q)))
  list(method = wf$name, table = tab, w = w, check = check,
       rationale = if (is.null(X)) "Robust standard error with the supplied scores treated as known." else
         "M-estimation standard error, which carries the estimation of the propensity score.",
       note = if (is.null(X)) "The standard error treats the supplied scores as known." else
         "The standard error accounts for the estimation of the propensity score.")
}

# Greedy 1:1 nearest neighbour on the logit score without replacement, highest scores first.
match_pairs <- function(e, z, caliper) {
  lp <- stats::qlogis(e); cal <- caliper * stats::sd(lp); pool <- which(z == 0); free <- rep(TRUE, length(pool))
  pair <- rep(NA_integer_, length(z)); k <- 0L
  for (i in which(z == 1)[order(-e[z == 1])]) {
    d <- abs(lp[pool] - lp[i]); d[!free] <- Inf; j <- which.min(d)
    if (length(j) && d[j] <= cal) { k <- k + 1L; pair[c(i, pool[j])] <- k; free[j] <- FALSE }
  }
  pair
}

ps_matching <- function(y, z, e, caliper, effect, surv, q) {
  pair <- match_pairs(e, z, caliper); np <- max(c(0L, pair), na.rm = TRUE)
  if (np < 2) stop("Fewer than two matched pairs: widen `caliper`.", call. = FALSE)
  lost <- sum(z == 1 & is.na(pair))
  check <- assumption_check("Matched treated", if (lost) "warning" else "acceptable", paste0(
    np, " pair(s); ", lost, " treated unit(s) without a control within the caliper",
    if (lost) ", so the estimand is the effect in the matched treated." else "."))
  method <- paste0("1:1 nearest-neighbour matching on the logit propensity score",
                   if (is.finite(caliper)) paste0(" (caliper ", caliper, " SD)"))
  m <- !is.na(pair)
  if (surv) {
    ym <- y[m]; zm <- z[m]; pm <- pair[m]
    tab <- .rbind_rows(vrow("Robust, pairs as clusters", cox_contrast(survival::coxph(ym ~ zm, cluster = pm), q)),
                 vrow("Model-based Cox (ignores the matching)", cox_contrast(survival::coxph(ym ~ zm), q)))
    method <- paste0(method, ", Cox model")
  } else {
    o <- order(pair[m], -z[m]); Y <- matrix(y[m][o], ncol = 2, byrow = TRUE)
    mu <- colMeans(Y)
    tab <- .rbind_rows(vrow("Paired, pairs as clusters", contrast_mu(mu, stats::cov(Y) / np, effect, q)),
                 vrow("Unpaired (ignores the matching)", contrast_mu(mu, diag(apply(Y, 2, stats::var)) / np, effect, q)))
  }
  list(method = method, table = tab, w = as.numeric(m), check = check,
       rationale = "Matched pairs are the unit of analysis, so the test is paired (pairs as clusters).",
       note = "The test treats matched pairs as the unit of analysis.")
}

ps_strata <- function(y, z, e, k, estimand, effect, surv, q) {
  s <- cut(e, unique(stats::quantile(e, 0:k / k)), include.lowest = TRUE, labels = FALSE)
  st <- .map_dfr(sort(unique(s)), function(j) {
    i <- s == j; y1 <- y[i & z == 1]; y0 <- y[i & z == 0]
    if (length(y1) < 2 || length(y0) < 2) stop("Stratum ", j, " has fewer than two units in an arm: lower `strata`.",
                                                call. = FALSE)
    .bt(stratum = j, ps_low = min(e[i]), ps_high = max(e[i]), n_treated = length(y1), n_control = length(y0),
        mean_treated = if (surv) NA_real_ else mean(y1), mean_control = if (surv) NA_real_ else mean(y0),
        var_treated = if (surv) NA_real_ else stats::var(y1), var_control = if (surv) NA_real_ else stats::var(y0))
  })
  a <- if (estimand == "ATE") st$n_treated + st$n_control else st$n_treated
  st$weight <- a / sum(a)
  nk <- (st$n_treated + st$n_control)[s]; w <- if (estimand == "ATE") ifelse(z == 1, nk / st$n_treated[s],
    nk / st$n_control[s]) else ifelse(z == 1, 1, st$n_treated[s] / st$n_control[s])
  check <- assumption_check("Strata", "acceptable", paste0(nrow(st), " strata; smallest arm in a stratum has ",
                                                           min(st$n_treated, st$n_control), " unit(s)."))
  method <- paste0("Stratification on ", nrow(st), " propensity score strata")
  if (surv) {
    tab <- vrow("Cox model stratified on the strata", cox_contrast(survival::coxph(y ~ z + survival::strata(s)), q))
    method <- paste0(method, ", stratified Cox model")
  } else {
    mu <- with(st, c(sum(weight * mean_treated), sum(weight * mean_control)))
    V <- with(st, diag(c(sum(weight^2 * var_treated / n_treated), sum(weight^2 * var_control / n_control))))
    tab <- vrow("Stratified, within-stratum variances", contrast_mu(mu, V, effect, q))
  }
  list(method = method, table = tab, w = w, check = check, strata = st,
       rationale = "Stratum-specific comparisons are averaged with weights of the target population.",
       note = "The variance pools the within-stratum variances.")
}

ps_plot <- function(e, g, trt) {
  d <- data.frame(ps = e, group = g)
  ggplot2::ggplot(d, ggplot2::aes(.data$ps, fill = .data$group, colour = .data$group)) +
    ggplot2::geom_density(alpha = 0.25, adjust = 0.8) +
    ggplot2::scale_fill_manual(values = unname(TFCOL[c("pt", "a1")])) +
    ggplot2::scale_colour_manual(values = unname(TFCOL[c("pt", "a1")])) +
    ggplot2::coord_cartesian(xlim = c(0, 1)) +
    ggplot2::labs(x = "Propensity score", y = "Density", fill = trt, colour = trt,
                  subtitle = "Overlap of the propensity score between arms") + tftheme()
}
