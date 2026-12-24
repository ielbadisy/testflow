# Time and status (and the group of a one-term comparison) given as calls, such as Surv(days / 365, st == 2),
# become columns of their own.
surv_vars <- function(formula, data, group = FALSE) {
  tm <- as.list(formula[[2]])[2:3]
  nm <- vapply(tm, term_name, "")
  if (group && !several_terms(formula[[3]])) tm <- c(tm, formula[[3]])
  f <- stats::as.formula(paste(deparse(formula), collapse = " "))
  f[[2]] <- swap_terms(f[[2]], tm); f[[3]] <- swap_terms(f[[3]], tm[-(1:2)])
  environment(f) <- parent.frame()  # where update() and drop1() find `df`
  list(f = f, time = nm[1], status = nm[2], data = eval_terms(formula, data, tm))
}

#' Kaplan-Meier and log-rank survival workflow
#'
#' @param formula A formula such as `Surv(time, status) ~ group`, with a
#'   grouping factor of two or more levels.
#' @param data A data frame.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param risktable Logical; if `TRUE` (default) the numbers at risk per
#'   group are printed under the curves at the x-axis breaks.
#' @param times Optional x-axis break times (and risk-table times). Default
#'   `NULL` uses pretty breaks over the follow-up.
#' @param rho Fleming-Harrington weight exponent passed to
#'   [survival::survdiff()]: each event time is weighted by
#'   \eqn{\hat S(t-)^\rho}. `0` (default) gives the log-rank test, `1` the
#'   Peto-Peto modification of the Gehan-Wilcoxon test, which gives more
#'   weight to early differences.
#' @param alternative `"two.sided"` (default), `"greater"` or `"less"`. A
#'   one-sided test is available for two groups only: `"greater"` states that
#'   the second level has the higher hazard (hazard ratio second vs first
#'   level above 1), `"less"` that it has the lower hazard.
#' @param timepoint Optional single time \eqn{t} (two groups only). When
#'   given, the primary result is the test of equal Kaplan-Meier survival at
#'   \eqn{t}, \eqn{H_0: S_1(t) = S_2(t)}, instead of the log-rank test (kept
#'   in `$alternative_tests$logrank`), and the effect size is the survival
#'   difference \eqn{S_2(t) - S_1(t)} (second level minus first) with its
#'   Wald CI. Two-sided only. Default `NULL`.
#' @param method Scale of the fixed-time test: `"linear"` (default) compares
#'   the survival probabilities, `"cloglog"` their complementary log-log
#'   transforms \eqn{\log(-\log S(t))}, which behaves better when
#'   \eqn{S(t)} is near 0 or 1 or the groups are small. Used only with
#'   `timepoint`.
#' @return A `testflow` object with class `testflow_survival`. The object is
#' a list containing the cleaned data, per-group descriptive survival
#' statistics, the log-rank test as the primary result with null hypothesis,
#' the Kaplan-Meier curve data, a companion univariate hazard ratio as the
#' effect size, optional `ggplot`, original call, and report text. The
#' log-rank p-value is in `$primary_test$p.value` (there is no top-level
#' `$p_value`). The hazard ratio, with its 95% Wald CI (`conf.low`,
#' `conf.high`), is in `$effect_size`; its name states the comparison, for
#' example "Hazard ratio (F vs M)", where the second factor level is compared
#' to the first (reference) level. With more than two groups there is one
#' row per level against the reference. Relevel the factor to change the
#' reference. The Cox model table is in `$alternative_tests$cox`.
#'
#' With `timepoint`, `$primary_test` holds the fixed-time z test
#' (`statistic` = z), `$effect_size` the survival difference, and
#' `$alternative_tests` adds `survival_at` (each group's \eqn{S(t)} with
#' Greenwood SE and CI), `logrank` and `hazard_ratio`. The plot marks
#' \eqn{t} with a vertical dashed line.
#' @details
#' For \eqn{k} groups, the log-rank test compares observed to expected
#' events under the null of equal survival distributions:
#' \deqn{\chi^2 = (O - E)^\top V^{-} (O - E) \sim \chi^2_{k-1}}
#' With two groups this is \eqn{\chi^2 = z^2}, with
#' \eqn{z = (O_2 - E_2)/\sqrt{V_{22}}} for the second level; the signed
#' \eqn{z} is stored in `$primary_test$z` and gives the one-sided p-value
#' when `alternative` is `"greater"` (\eqn{P(Z > z)}) or `"less"`
#' (\eqn{P(Z < z)}). A one-sided test prints the signed \eqn{z}; a two-sided
#' test prints \eqn{\chi^2_{k-1}}.
#'
#' With `rho > 0` the observed and expected counts at each event time are
#' weighted by \eqn{\hat S(t-)^\rho} (Kaplan-Meier of the pooled sample), the
#' \eqn{G^\rho} family of Harrington & Fleming (1982).
#'
#' The companion effect size is the hazard ratio from a univariate Cox model
#' on the same grouping factor, \eqn{HR = e^{\hat\beta}}, reported with its
#' Wald confidence interval; the hazard ratio is not itself part of the
#' log-rank test and can disagree with it under strongly non-proportional
#' hazards.
#'
#' Fixed time point (Klein, Logan, Harhoff & Andersen 2007). With
#' Kaplan-Meier estimates \eqn{\hat S_g(t)} and Greenwood variances
#' \eqn{\hat V_g = \hat S_g(t)^2 \sum_{t_i \le t} d_i / \{n_i(n_i - d_i)\}},
#' the linear test is
#' \deqn{z = \frac{\hat S_2(t) - \hat S_1(t)}{\sqrt{\hat V_1 + \hat V_2}}}
#' and the complementary log-log test uses
#' \eqn{g = \log(-\log \hat S(t))}, \eqn{\mathrm{Var}(g) = \hat V / \{\hat S(t) \log \hat S(t)\}^2}:
#' \deqn{z = \frac{g_2 - g_1}{\sqrt{\mathrm{Var}(g_1) + \mathrm{Var}(g_2)}}}
#' with a two-sided p-value \eqn{2\{1 - \Phi(|z|)\}}. The difference
#' \eqn{\hat S_2(t) - \hat S_1(t)} is reported with the Wald interval
#' \eqn{\pm z_{1-\alpha/2}\sqrt{\hat V_1 + \hat V_2}} for both methods. The
#' test does not assume proportional hazards and answers a question about one
#' time point, which must be chosen before seeing the data.
#' @references
#' Kaplan EL, Meier P. Nonparametric estimation from incomplete
#' observations. *Journal of the American Statistical Association*.
#' 1958;53(282):457-481.
#'
#' Mantel N. Evaluation of survival data and two new rank order statistics
#' arising in its consideration. *Cancer Chemotherapy Reports*.
#' 1966;50(3):163-170.
#'
#' Harrington DP, Fleming TR. A class of rank test procedures for censored
#' survival data. *Biometrika*. 1982;69(3):553-566.
#'
#' Klein JP, Logan B, Harhoff M, Andersen PK. Analyzing survival curves at
#' a fixed point in time. *Statistics in Medicine*. 2007;26(24):4505-4519.
#' @export
testsurvival <- function(formula, data, alpha = 0.05, plot = TRUE, na.rm = TRUE, risktable = TRUE, times = NULL,
                         rho = 0, alternative = c("two.sided", "greater", "less"), timepoint = NULL,
                         method = c("linear", "cloglog")) {
  alternative <- match.arg(alternative); method <- match.arg(method)
  s <- surv_vars(formula, data, group = TRUE)
  formula_obj <- s$f; time_nm <- s$time; status_nm <- s$status; group_nm <- all.vars(formula_obj[[3]])[1]

  df <- drop_missing(s$data, c(time_nm, status_nm, group_nm), na.rm = na.rm)
  df[[group_nm]] <- droplevels(as.factor(df[[group_nm]]))
  lv <- levels(df[[group_nm]]); k <- length(lv)
  if (k < 2) stop("`", group_nm, "` needs at least two groups.", call. = FALSE)
  if (k > 2 && alternative != "two.sided") stop("A one-sided test needs exactly two groups.", call. = FALSE)
  if (!is.null(timepoint) && (k != 2 || alternative != "two.sided" || length(timepoint) != 1 || timepoint <= 0))
    stop("`timepoint` needs one positive time, two groups and a two-sided test.", call. = FALSE)

  fit_km <- survival::survfit(formula_obj, data = df)
  # survdiff() needs a syntactic group name.
  lr_f <- formula_obj; lr_f[[3]] <- do.call(substitute, list(lr_f[[3]], stats::setNames(list(quote(.g)), group_nm)))
  fit_logrank <- survival::survdiff(lr_f, data = transform(as.data.frame(df), .g = df[[group_nm]]), rho = rho)
  fit_cox <- survival::coxph(formula_obj, data = df)

  km_table <- broom::tidy(fit_km)
  km_table$strata <- sub(paste0(group_nm, "="), "", km_table$strata, fixed = TRUE)
  summary_table <- summary(fit_km)$table
  descriptives <- .bt(
    group = sub(paste0(group_nm, "="), "", rownames(summary_table), fixed = TRUE),
    n = unname(summary_table[, "records"]),
    events = unname(summary_table[, "events"]),
    median_survival = unname(summary_table[, "median"])
  )

  chisq <- fit_logrank$chisq
  lr_df <- k - 1
  # Signed z of the second level (two groups): positive when it has more events than expected.
  z <- if (k == 2) unname((fit_logrank$obs[2] - fit_logrank$exp[2]) / sqrt(fit_logrank$var[2, 2])) else NA_real_
  lr_p <- switch(alternative, two.sided = stats::pchisq(chisq, lr_df, lower.tail = FALSE),
                 greater = stats::pnorm(z, lower.tail = FALSE), less = stats::pnorm(z))

  hr_ci <- exp(stats::confint(fit_cox))
  # The Cox HR compares each later level to the first (reference) level;
  # name both so the direction is explicit when level order changes.
  effect <- .bt(
    name = paste0("Hazard ratio (", lv[-1], " vs ", lv[1], ")"),
    estimate = unname(exp(stats::coef(fit_cox))),
    magnitude = NA_character_,
    conf.low = unname(hr_ci[, 1]),
    conf.high = unname(hr_ci[, 2])
  )

  test_nm <- if (rho == 0) "Log-rank test" else
    paste0("Weighted log-rank test (Fleming-Harrington rho = ", format(rho), if (rho == 1) ", Peto-Peto", ")")
  if (alternative != "two.sided") test_nm <- paste0(test_nm, ", one-sided")
  # The log-rank test has no confidence interval; the HR CI lives with the
  # effect size and the Cox table, not on the log-rank row.
  primary <- .bt(
    method = test_nm,
    statistic = chisq,
    parameter = lr_df,
    p.value = lr_p,
    z = z,
    alternative = alternative
  )
  h0 <- switch(alternative,
    two.sided = paste0("H0: the survival distributions are equal across levels of ", group_nm, "."),
    greater = paste0("H0: the hazard in ", group_nm, " = ", lv[2], " is not higher than in ", lv[1],
                     " (H1: higher hazard in ", lv[2], ")."),
    less = paste0("H0: the hazard in ", group_nm, " = ", lv[2], " is not lower than in ", lv[1],
                  " (H1: lower hazard in ", lv[2], ")."))

  cox <- broom::tidy(fit_cox, conf.int = TRUE, exponentiate = TRUE); cox$term <- gsub("`", "", cox$term)
  alt <- list(kaplan_meier = km_table, cox = cox)
  if (!is.null(timepoint)) {
    tp <- kmtimetest(fit_km, timepoint, method, alpha, lv)
    alt <- c(alt, list(survival_at = tp$at, logrank = add_null_hypothesis(primary, h0), hazard_ratio = effect))
    test_nm <- tp$test$method; primary <- tp$test; effect <- tp$effect
    h0 <- paste0("H0: S1(t) = S2(t) at t = ", format(timepoint), " (", group_nm, " = ", lv[1], " vs ", lv[2], ").")
  }
  plt <- if (plot) km_plot(fit_km, lv, group_nm, time_nm, risktable, times,
                           if (is.null(timepoint)) paste0(test_nm, ", ", pstr(primary$p.value), if (k == 2)
                             paste0("; ", effstr(effect))) else paste0("Survival at t = ", format(timepoint), " (",
                             method, "), ", pstr(primary$p.value), "; difference ", lv[2], " - ", lv[1], " = ",
                             format_stat(effect$estimate), " (", 100 * (1 - alpha), "% CI ", format_stat(effect$conf.low), " to ",
                             format_stat(effect$conf.high), ")"),
                           timepoint) else NULL

  out <- new_testflow(
    "survival",
    "Kaplan-Meier and log-rank",
    time_nm,
    group_nm,
    data = df,
    descriptives = descriptives,
    assumptions = assumption_checks(check_independence_note("Independent censoring is assumed.")),
    recommended = list(test = test_nm, rationale = if (!is.null(timepoint))
      paste0("Two-group comparison of survival at the prespecified time t = ", format(timepoint), ".") else if (k == 2)
      "Two-group comparison of survival distributions." else
      paste0("Comparison of survival distributions across ", k, " groups.")),
    primary_test = add_null_hypothesis(primary, h0),
    alternative_tests = alt,
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "survival"
  )
  out$interpretation <- make_report(out, alpha)
  out
}

#' Cox proportional hazards regression workflow
#'
#' @param formula A formula such as `Surv(time, status) ~ x1 + x2`.
#' @param data A data frame.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param units Optional named numeric vector of units for numeric
#'   predictors, for example `c(age = 10)` for the hazard ratio per 10
#'   years. The plot, the printed table and `$alternative_tests$hazard_ratios`
#'   (and `crude`) are rescaled, with a `per` column giving the unit;
#'   `$alternative_tests$coefficients` stays on the log scale per raw unit.
#' @param crude Logical; if `TRUE`, the plot adds the crude hazard ratio of
#'   each predictor (one univariable Cox model per predictor, same rows) in
#'   grey under the adjusted one. The crude table is stored in
#'   `$alternative_tests$crude` on the hazard-ratio scale (`estimate`,
#'   `conf.low`, `conf.high`). Default `FALSE`.
#' @param labels,unitlabels Optional plot labels, see
#'   [testlogisticregression()].
#' @param term Optional character vector naming the model term(s) of the
#'   question, as in the formula (for example `"fin"`). The joint Wald test
#'   of their coefficients then becomes the primary result, with the
#'   likelihood-ratio test of dropping them in `$alternative_tests$term_lr`
#'   and the omnibus likelihood-ratio test of all predictors in
#'   `$alternative_tests$omnibus`. For a term with a single coefficient the
#'   effect size is its hazard ratio with Wald CI. Default `NULL` keeps the
#'   omnibus test as the primary result.
#' @return A `testflow` object with class `testflow_cox`. The object is a
#' list containing the cleaned data, descriptive statistics, proportional-
#' hazards assumption checks (the global `cox.zph()` test, then one row per
#' term named `"Proportional hazards (<term>)"`), the overall likelihood-ratio test as the
#' primary result with null hypothesis, the per-term hazard-ratio
#' coefficient table, the concordance index as the effect size, optional
#' `ggplot`, original call, and report text.
#' @details
#' With predictors \eqn{x_1, \ldots, x_p}, the Cox model leaves the baseline
#' hazard \eqn{h_0(t)} unspecified:
#' \deqn{h(t \mid x) = h_0(t)\exp(\beta_1 x_1 + \cdots + \beta_p x_p)}
#'
#' Coefficients are reported as hazard ratios \eqn{HR_j = e^{\beta_j}}. The
#' overall model test is the likelihood-ratio test against the model with no
#' predictors, on \eqn{p} degrees of freedom (or more, for multi-level
#' factor terms).
#'
#' With `term`, the primary result is the Wald test of the \eqn{q}
#' coefficients \eqn{\hat\beta_T} of the named term(s),
#' \eqn{W = \hat\beta_T^\top \hat V_T^{-1} \hat\beta_T \sim \chi^2_q},
#' the usual test when a trial or study asks about one exposure adjusted for
#' the others. The likelihood-ratio test compares the model with the model
#' refitted without the term(s), on the same rows.
#'
#' The proportional-hazards assumption is checked via the correlation
#' between scaled Schoenfeld residuals and time (Grambsch & Therneau, 1994);
#' a significant test suggests a predictor's effect on the hazard changes
#' over time.
#' @references
#' Cox DR. Regression models and life-tables. *Journal of the Royal
#' Statistical Society: Series B*. 1972;34(2):187-202.
#'
#' Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics
#' based on weighted residuals. *Biometrika*. 1994;81(3):515-526.
#' @export
testcox <- function(formula, data, alpha = 0.05, plot = TRUE, na.rm = TRUE, units = NULL, crude = FALSE,
                    labels = NULL, unitlabels = NULL, term = NULL) {
  s <- surv_vars(formula, data); formula_obj <- s$f; time_nm <- s$time; status_nm <- s$status
  predictor_nms <- all.vars(formula_obj[[3]])

  df <- drop_missing(s$data, c(time_nm, status_nm, predictor_nms), na.rm = na.rm)
  fit <- survival::coxph(formula_obj, data = df)
  g <- broom::glance(fit)
  logtest <- summary(fit)$logtest

  coefs_hr <- broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE)
  names(coefs_hr)[names(coefs_hr) == "estimate"] <- "hazard_ratio"
  coefs_log <- broom::tidy(fit, conf.int = TRUE)

  zph <- survival::cox.zph(fit)
  zph_global <- zph$table["GLOBAL", ]
  ph_check <- assumption_check(
    "Proportional hazards",
    ifelse(zph_global["p"] >= alpha, "acceptable", "not acceptable"),
    ifelse(zph_global["p"] >= alpha, "No evidence against proportional hazards.", "Scaled Schoenfeld residuals are associated with time; proportional hazards may be violated."),
    method = "Schoenfeld residual test (Grambsch-Therneau)",
    statistic = unname(zph_global["chisq"]),
    p_value = unname(zph_global["p"])
  )
  zt <- zph$table[rownames(zph$table) != "GLOBAL", , drop = FALSE]
  ph_terms <- .map_dfr(rownames(zt), function(tm) assumption_check(
    paste0("Proportional hazards (", tm, ")"), ifelse(zt[tm, "p"] >= alpha, "acceptable", "not acceptable"),
    ifelse(zt[tm, "p"] >= alpha, "No evidence that this term's effect changes over time.",
           "This term's scaled Schoenfeld residuals trend with time; its hazard ratio may vary over follow-up."),
    method = "Schoenfeld residual test (Grambsch-Therneau)", statistic = unname(zt[tm, "chisq"]), p_value = unname(zt[tm, "p"]),
    details = paste0("df = ", zt[tm, "df"])))

  effect <- .bt(name = "Concordance index", estimate = unname(g$concordance), magnitude = NA_character_)
  omnibus <- .bt(
    method = "Cox proportional hazards regression (likelihood-ratio test)",
    statistic = unname(logtest["test"]),
    parameter = unname(logtest["df"]),
    p.value = unname(logtest["pvalue"])
  )
  h0 <- paste0("H0: none of ", paste(predictor_nms, collapse = ", "), " are associated with the hazard (all log hazard ratios equal 0).")
  primary <- omnibus; term_lr <- NULL; caption <- paste0("Likelihood-ratio test, ", pstr(unname(logtest["pvalue"])))
  if (!is.null(term)) {
    tl <- attr(stats::terms(fit), "term.labels")
    bad <- setdiff(term, tl)
    if (length(bad)) stop("`term` not in the model: ", paste(bad, collapse = ", "), ". Terms: ", paste(tl, collapse = ", "), ".", call. = FALSE)
    j <- unlist(fit$assign[term], use.names = FALSE); b <- stats::coef(fit)[j]
    w <- drop(crossprod(b, solve(stats::vcov(fit)[j, j, drop = FALSE], b)))
    rest <- setdiff(tl, term)
    fit0 <- survival::coxph(stats::reformulate(if (length(rest)) rest else "1", formula_obj[[2]]), data = df)
    lr <- 2 * (fit$loglik[2] - utils::tail(fit0$loglik, 1))
    tn <- paste(term, collapse = ", ")
    primary <- .bt(method = paste0("Cox proportional hazards regression (Wald test of ", tn, ")"),
                   statistic = w, parameter = length(j), p.value = stats::pchisq(w, length(j), lower.tail = FALSE))
    term_lr <- .bt(method = paste0("Likelihood-ratio test of ", tn), statistic = lr, parameter = length(j),
                   p.value = stats::pchisq(lr, length(j), lower.tail = FALSE))
    others <- setdiff(predictor_nms, all.vars(stats::reformulate(term)))
    h0 <- paste0("H0: ", tn, " ", if (length(term) > 1) "are" else "is", " not associated with the hazard",
                 if (length(j) > 1) paste0(" (all ", if (length(term) > 1) "their" else "its", " log hazard ratios equal 0)") else " (hazard ratio = 1)",
                 if (length(others)) paste0(", adjusted for ", paste(others, collapse = ", ")), ".")
    if (length(j) == 1) {
      ci <- exp(b + c(-1, 1) * stats::qnorm(1 - alpha / 2) * sqrt(stats::vcov(fit)[j, j]))
      effect <- .bt(name = paste0("Hazard ratio (", names(b), ")"), estimate = unname(exp(b)), magnitude = NA_character_,
                    conf.low = ci[1], conf.high = ci[2])
    }
    caption <- paste0("Wald test of ", tn, ", ", pstr(primary$p.value))
  }

  cr <- if (crude) .map_dfr(attr(stats::terms(fit), "term.labels"), function(tm) broom::tidy(survival::coxph(
    stats::reformulate(tm, formula_obj[[2]]), data = df), conf.int = TRUE))
  # The test sits in the caption, so a plot without title has nothing in the title slot.
  plt <- if (plot) ratio_plot(coefs_log, "Hazard ratio, 95% CI (log scale)", predictor_nms, units, crude = cr,
                              caption = caption,
                              labels = labels, unitlabels = unitlabels) else NULL
  coefs_hr <- perunit(coefs_hr, units, "hazard_ratio")
  if (crude) { for (v in c("estimate", "conf.low", "conf.high")) cr[[v]] <- exp(cr[[v]]); cr <- perunit(cr, units, "estimate") }

  out <- new_testflow(
    "cox",
    "Cox proportional hazards regression",
    time_nm,
    paste(predictor_nms, collapse = ", "),
    data = df,
    descriptives = descriptives_numeric(df, intersect(predictor_nms, names(df)[vapply(df, is.numeric, logical(1))])),
    assumptions = assumption_checks(check_independence_note("Independent censoring is assumed."), ph_check, ph_terms),
    recommended = list(test = "Cox proportional hazards regression", rationale = "Time-to-event outcome modeled as a function of the predictors."),
    primary_test = add_null_hypothesis(primary, h0),
    alternative_tests = c(list(coefficients = coefs_log, hazard_ratios = coefs_hr), if (crude) list(crude = cr),
                          if (!is.null(term)) list(term_lr = term_lr, omnibus = add_null_hypothesis(omnibus, paste0(
                            "H0: none of ", paste(predictor_nms, collapse = ", "), " are associated with the hazard.")))),
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "cox"
  )
  out$interpretation <- make_report(out, alpha)
  out
}

# Ratio table (exp scale) per `units` of each numeric term: exp(u * b), SE u * se, plus a `per` column.
perunit <- function(tab, units, est) {
  if (is.null(units)) return(tab)
  u <- unitof(tab$term, units)
  for (v in c(est, "conf.low", "conf.high")) tab[[v]] <- tab[[v]]^u
  tab$std.error <- u * tab$std.error; tab$per <- u; tab
}

# Two-group test of Kaplan-Meier survival at time t (Greenwood variance; linear or cloglog scale), with the
# survival difference (second minus first level) and its Wald CI.
kmtimetest <- function(fit, t, method, alpha, lv) {
  s <- summary(fit, times = t, extend = TRUE)
  if (length(s$surv) != 2 || any(s$n.risk == 0))
    stop("`timepoint` lies beyond the follow-up of a group: no one is at risk at t = ", format(t), ".", call. = FALSE)
  S <- s$surv; v <- s$std.err^2; d <- S[2] - S[1]; se <- sqrt(sum(v)); zq <- stats::qnorm(1 - alpha / 2)
  z <- if (method == "linear") d / se else {
    if (any(S <= 0 | S >= 1)) stop("`method = \"cloglog\"` needs 0 < S(t) < 1 in both groups.", call. = FALSE)
    # Sign as for the difference: log(-log S) decreases in S.
    g <- log(-log(S)); (g[1] - g[2]) / sqrt(sum(v / (S * log(S))^2))
  }
  nm <- paste0("Kaplan-Meier survival at t = ", format(t), " (Greenwood, ", method, " scale)")
  list(test = .bt(method = nm, statistic = z, statistic.label = "z", parameter = NA_real_,
                  p.value = 2 * stats::pnorm(-abs(z)), z = z, alternative = "two.sided"),
       effect = .bt(name = paste0("Survival difference at t = ", format(t), " (", lv[2], " - ", lv[1], ")"),
                    estimate = d, magnitude = NA_character_, conf.low = d - zq * se, conf.high = d + zq * se),
       at = .bt(group = lv, time = t, n.risk = s$n.risk, surv = S, std.err = s$std.err, conf.low = s$lower,
                conf.high = s$upper))
}

# Kaplan-Meier curves with stepped CI bands from (0, 1) and, below the axis, the numbers at risk per group.
km_plot <- function(fit, lv, group, xlab, risktable = TRUE, times = NULL, subtitle = NULL, timepoint = NULL) {
  k <- length(lv); s <- summary(fit, censored = TRUE); g <- factor(sub("^.*=", "", s$strata), lv)
  d <- data.frame(time = s$time, surv = s$surv, lo = s$lower, hi = s$upper, g = g)
  d <- rbind(data.frame(time = 0, surv = 1, lo = 1, hi = 1, g = factor(lv, lv)), d)
  d <- d[order(d$g, d$time), ]
  # Stepped band: each row also ends where the next one starts.
  nx <- stats::ave(d$time, d$g, FUN = function(t) c(t[-1], t[length(t)]))
  band <- rbind(d, transform(d, time = nx)); band <- band[order(band$g, band$time, -band$surv), ]
  br <- times %||% pretty(c(0, max(d$time)))
  br <- br[br <= max(d$time)]
  col <- tfpal(k)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$time, colour = .data$g, fill = .data$g)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), data = band, alpha = 0.12, colour = NA) +
    ggplot2::geom_step(ggplot2::aes(y = .data$surv), linewidth = 0.8) +
    ggplot2::scale_colour_manual(values = col) + ggplot2::scale_fill_manual(values = col) +
    ggplot2::scale_x_continuous(breaks = br) +
    ggplot2::labs(subtitle = subtitle, x = xlab, y = "Survival probability", colour = group, fill = group) +
    tftheme() + ggplot2::theme(legend.position = "top")
  # Dashed line at the tested time, kept above the risk table.
  if (!is.null(timepoint)) p <- p + ggplot2::annotate("segment", x = timepoint, xend = timepoint, y = 0, yend = 1,
                                                      linetype = "dashed", colour = "grey45")
  if (!risktable) return(p + ggplot2::scale_y_continuous(limits = c(0, 1)))
  nr <- summary(fit, times = br, extend = TRUE)
  rt <- data.frame(time = nr$time, n = nr$n.risk, g = factor(sub("^.*=", "", nr$strata), lv))
  yr <- -0.09 - 0.09 * seq_len(k); rt$y <- yr[as.integer(rt$g)]
  # Group names and the "At risk" header sit left of the panel, under the y-axis labels.
  lab <- data.frame(y = c(-0.09, yr), label = c("At risk", lv))
  p + ggplot2::geom_text(ggplot2::aes(y = .data$y, label = .data$n), data = rt, size = 3, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(x = -Inf, y = .data$y, label = .data$label), data = lab, inherit.aes = FALSE,
                       hjust = 1.1, size = 3, colour = c(TFCOL[["pt"]], col)) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(min(yr) - 0.04, 1)) +
    ggplot2::coord_cartesian(clip = "off")
}
