#' Multiple linear regression workflow
#'
#' @param formula A formula such as `outcome ~ x1 + x2 + x3`.
#' @param data A data frame.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param pretests Logical. If `TRUE` (default), the Shapiro-Wilk (residual
#'   normality) and Breusch-Pagan (homoscedasticity) tests are run and
#'   reported as assumption checks. `FALSE` skips both tests and records the
#'   two assumptions as `"not checked"` (inspect the residual plot instead);
#'   the fit and the primary test are unchanged.
#' @param term Optional character vector of term labels as written in the
#'   formula (for example `"sex"` or `"neuroticism:extraversion"`; the order
#'   of the variables in an interaction does not matter) naming the
#'   coefficient(s) of the question. Their F test, the model against the
#'   same model without these terms on the same rows, becomes
#'   `$primary_test`, and the omnibus test of all terms moves to
#'   `$alternative_tests$omnibus`. Default `NULL` keeps the omnibus test as
#'   the primary result. Dropping a main effect that stays inside an
#'   interaction gives a warning (the test then depends on the coding of the
#'   other variable).
#' @param view Plot: `"auto"` (default) draws the fitted lines by group over
#'   the data when the model has one numeric and one factor predictor (ANCOVA),
#'   and residuals against fitted values otherwise; `"fitted"` and
#'   `"residuals"` force one view.
#' @return A `testflow` object with class `testflow_linear_regression`. The
#' object is a list containing the cleaned data, descriptive statistics,
#' residual/homoscedasticity/multicollinearity assumption checks, the overall
#' model F-test (or the F test of `term`) as the primary result with null
#' hypothesis, the per-term coefficient table, the F test of each term
#' (`$alternative_tests$terms`, as `drop1(test = "F")`), R squared and adjusted R squared as the effect size,
#' optional `ggplot`, original call, and report text.
#' @details
#' For predictors \eqn{x_1, \ldots, x_p} and \eqn{n} observations, ordinary
#' least squares fits:
#' \deqn{y_i = \beta_0 + \beta_1 x_{1i} + \cdots + \beta_p x_{pi} + \varepsilon_i}
#'
#' The overall model test compares the fitted model to an intercept-only
#' model:
#' \deqn{F = \frac{(SS_{total}-SS_{res})/p}{SS_{res}/(n-p-1)} \sim F_{p,\,n-p-1}}
#'
#' \deqn{R^2 = 1 - \frac{SS_{res}}{SS_{total}}, \qquad
#' R^2_{adj} = 1 - (1-R^2)\frac{n-1}{n-p-1}}
#'
#' The multicollinearity check uses variance inflation factors
#' ([car::vif()]). When the model has interaction terms, they are computed
#' on the main-effects model: a product term is collinear with its
#' components by construction.
#' @references
#' Draper NR, Smith H. *Applied Regression Analysis* (3rd ed.). Wiley; 1998.
#' @export
testlinearregression <- function(formula, data, alpha = 0.05, plot = TRUE, na.rm = TRUE, pretests = TRUE,
                                 view = c("auto", "fitted", "residuals"), term = NULL) {
  view <- match.arg(view)
  formula_obj <- stats::as.formula(paste(deparse(formula), collapse = " "))
  outcome_nm <- all.vars(formula_obj[[2]])[1]
  predictor_nms <- all.vars(formula_obj[[3]])
  df <- drop_missing(data, c(outcome_nm, predictor_nms), na.rm = na.rm)
  fit <- stats::lm(formula_obj, data = df)
  refit <- function(f) stats::lm(f, data = df)
  g <- broom::glance(fit)
  coefs <- broom::tidy(fit, conf.int = TRUE)

  skip <- function(nm) assumption_check(nm, "not checked", "Formal pre-test skipped (pretests = FALSE); inspect the residual plot.")
  normality <- if (pretests) .residual_normality(stats::residuals(fit), alpha, "Residuals appear approximately normal.",
                                                 "Residuals deviate from normality.") else skip("Normality of residuals")

  nv <- if (pretests) car::ncvTest(fit)
  homoscedasticity <- if (!pretests) skip("Homoscedasticity") else assumption_check(
    "Homoscedasticity",
    ifelse(nv$p >= alpha, "acceptable", "not acceptable"),
    ifelse(nv$p >= alpha, "Residual variance looks constant across fitted values.", "Residual variance may depend on the fitted values (heteroscedasticity)."),
    method = "Breusch-Pagan (score test)",
    statistic = unname(nv$ChiSquare),
    p_value = nv$p
  )

  multicollinearity <- check_multicollinearity(fit, refit)

  effect <- .rbind_rows(r_squared_lm(fit), adjusted_r_squared_lm(fit))
  omni <- .bt(method = "Linear regression (overall F-test)", statistic = unname(g$statistic), parameter = unname(g$df),
              df.error = unname(g$df.residual), p.value = unname(g$p.value))
  q <- reg_question(fit, term, refit, "Linear regression", "F test", omni, outcome_nm, "slopes", "explain variation in")

  num <- vapply(df[predictor_nms], is.numeric, TRUE)
  anc <- length(predictor_nms) == 2 && sum(num) == 1
  if (view == "fitted" && !anc) stop("`view = \"fitted\"` needs one numeric and one factor predictor.", call. = FALSE)
  plt <- if (plot && (view == "fitted" || (view == "auto" && anc))) {
    xn <- predictor_nms[num]; gn <- predictor_nms[!num]; d <- as.data.frame(df)
    d[[gn]] <- factor(d[[gn]], lvls(d[[gn]])); k <- nlevels(d[[gn]])
    nd <- expand.grid(x = seq(min(d[[xn]]), max(d[[xn]]), length.out = 50), g = levels(d[[gn]]))
    names(nd) <- c(xn, gn); nd[[gn]] <- factor(nd[[gn]], levels(d[[gn]])); nd$.fit <- stats::predict(fit, nd)
    d1 <- stats::drop1(fit, test = "F")
    ggplot2::ggplot(d, ggplot2::aes(x = .data[[xn]], y = .data[[outcome_nm]], colour = .data[[gn]], shape = .data[[gn]])) +
      ggplot2::geom_point(alpha = 0.6, size = 1.4) +
      ggplot2::geom_line(ggplot2::aes(y = .data$.fit), data = nd, linewidth = 0.9) +
      ggplot2::scale_colour_manual(values = tfpal(k)) +
      ggplot2::scale_shape_manual(values = rep(c(16, 17, 15, 18, 1, 2), length.out = k)) +
      ggplot2::labs(subtitle = termp("Adjusted F test", .bt(term = rownames(d1)[-1], p.value = d1[["Pr(>F)"]][-1])),
                    caption = "Lines: fitted values by group.", x = xn, y = outcome_nm) +
      tftheme()
  } else if (plot) {
    ggplot2::ggplot(.bt(.fitted = stats::fitted(fit), .resid = stats::residuals(fit)),
                    ggplot2::aes(x = .data$.fitted, y = .data$.resid)) +
      ggplot2::geom_point(alpha = 0.6, colour = TFCOL[["pt"]]) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = TFCOL[["ink"]]) +
      ggplot2::geom_smooth(se = FALSE, method = "loess", formula = y ~ x, colour = TFCOL[["a1"]], linewidth = 0.7) +
      ggplot2::labs(subtitle = paste0("Residuals vs fitted, R-squared = ", format_stat(g$r.squared)),
                    x = "Fitted values", y = "Residuals") +
      tftheme()
  } else NULL

  out <- new_testflow(
    "linear_regression",
    "multiple linear regression",
    outcome_nm,
    paste(predictor_nms, collapse = ", "),
    data = df,
    descriptives = descriptives_numeric(df, numeric_columns(df, c(outcome_nm, predictor_nms))),
    assumptions = assumption_checks(check_independence_note(), normality, homoscedasticity, multicollinearity),
    recommended = list(test = "Linear regression", rationale = "Continuous outcome modeled as a linear function of the predictors."),
    primary_test = q$primary,
    alternative_tests = c(list(coefficients = coefs, terms = reg_termtab(fit, refit)), q$alt),
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "linear_regression"
  )
  out$interpretation <- make_report(out, alpha)
  out
}

#' Logistic regression workflow
#'
#' @param formula A formula such as `outcome ~ x1 + x2 + x3`, with a binary
#'   (two-level factor or 0/1 numeric) outcome.
#' @param data A data frame.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param units Optional named numeric vector of plotting units for numeric
#'   predictors, for example `c(age = 10)` to plot the odds ratio per 10
#'   years. Only the plot changes; tables stay per unit. An interaction
#'   coefficient is scaled by the product of the units of its numeric
#'   components (per 5 x per 5 = 25 product units), so its ratio of odds
#'   ratios matches the "(per 5) x (per 5)" label.
#' @param labels Optional named character vector of plot labels. A name that
#'   is a coefficient (for example `"smokeYes"`) replaces that whole label; a
#'   name that is a variable (for example `"smoke"`) replaces the variable part
#'   (`"Smoking: Yes"`). A numeric predictor keeps its "(per 10 years)" suffix
#'   from `units`/`unitlabels` unless its label already contains "per ".
#'   Default `NULL` keeps the column names.
#' @param unitlabels Optional named character vector of unit words for numeric
#'   predictors, for example `c(age = "years")` to label the term
#'   "age (per 10 years)" with `units = c(age = 10)`. Only the plot changes.
#' @param term Optional character vector of term labels as written in the
#'   formula (for example `"sex"` or `"neuroticism:extraversion"`; the order
#'   of the variables in an interaction does not matter) naming the
#'   coefficient(s) of the question. Their likelihood-ratio test, the model against the
#'   same model without these terms on the same rows, becomes
#'   `$primary_test`, and the omnibus test of all terms moves to
#'   `$alternative_tests$omnibus`. Default `NULL` keeps the omnibus test as
#'   the primary result. Dropping a main effect that stays inside an
#'   interaction gives a warning (the test then depends on the coding of the
#'   other variable).
#' @return A `testflow` object with class `testflow_logistic_regression`. The
#' object is a list containing the cleaned data, descriptive statistics,
#' multicollinearity/influential-point assumption checks, the likelihood-ratio
#' test (of all terms, or of `term`) as the primary result with null
#' hypothesis, the per-term coefficient tables on the log-odds and odds-ratio
#' scale, the likelihood-ratio test of each term (`$alternative_tests$terms`,
#' as `drop1(test = "LRT")`), McFadden's pseudo R squared as the effect size,
#' optional `ggplot`, original call, and report text.
#' @details
#' With outcome \eqn{y_i \in \{0,1\}} and predictors
#' \eqn{x_1, \ldots, x_p}:
#' \deqn{\log\frac{P(y_i=1)}{1-P(y_i=1)} = \beta_0 + \beta_1 x_{1i} + \cdots + \beta_p x_{pi}}
#'
#' Coefficients are reported on the log-odds scale and, exponentiated, as
#' odds ratios \eqn{OR_j = e^{\beta_j}}.
#'
#' The overall model test is the likelihood-ratio test against the
#' intercept-only model, using each model's residual deviance
#' \eqn{D = -2\log L}:
#' \deqn{LR = D_{null} - D_{model} \sim \chi^2_{p}}
#'
#' McFadden's pseudo R squared:
#' \deqn{R^2_{McFadden} = 1 - \frac{\log L_{model}}{\log L_{null}}}
#' It has no magnitude label: McFadden values run much lower than
#' \eqn{R^2} or eta squared (0.2 to 0.4 already indicates an excellent fit,
#' McFadden 1979), so the eta-squared cut-offs do not apply.
#'
#' The coefficient tables give Wald z p values next to profile-likelihood
#' intervals (broom), which can disagree near the alpha level; the
#' likelihood-ratio p values of `$alternative_tests$terms` agree with the
#' profile intervals. Interaction terms are handled in the
#' multicollinearity check as in [testlinearregression()].
#' @references
#' McFadden D. Quantitative methods for analysing travel behaviour of
#' individuals. In: Hensher DA, Stopher PR (eds). *Behavioural Travel
#' Modelling*. Croom Helm; 1979:279-318.
#'
#' Hosmer DW, Lemeshow S, Sturdivant RX. *Applied Logistic Regression* (3rd
#' ed.). Wiley; 2013.
#' @export
testlogisticregression <- function(formula, data, alpha = 0.05, plot = TRUE, na.rm = TRUE, units = NULL,
                                   labels = NULL, unitlabels = NULL, term = NULL) {
  formula_obj <- stats::as.formula(paste(deparse(formula), collapse = " "))
  outcome_nm <- all.vars(formula_obj[[2]])[1]
  predictor_nms <- all.vars(formula_obj[[3]])
  df <- drop_missing(data, c(outcome_nm, predictor_nms), na.rm = na.rm)

  outcome_vals <- unique(stats::na.omit(df[[outcome_nm]]))
  if (length(outcome_vals) != 2) {
    stop("`", outcome_nm, "` must have exactly two non-missing levels for logistic regression.", call. = FALSE)
  }
  if (!is.factor(df[[outcome_nm]])) df[[outcome_nm]] <- as.factor(df[[outcome_nm]])

  fit <- stats::glm(formula_obj, data = df, family = stats::binomial())
  refit <- function(f) stats::glm(f, data = df, family = stats::binomial())
  null_fit <- stats::update(fit, . ~ 1)

  coefs_log_odds <- broom::tidy(fit, conf.int = TRUE)
  coefs_or <- broom::tidy(fit, conf.int = TRUE, exponentiate = TRUE)
  names(coefs_or)[names(coefs_or) %in% c("estimate", "conf.low", "conf.high")] <- c("odds_ratio", "or.conf.low", "or.conf.high")

  multicollinearity <- check_multicollinearity(fit, refit)

  cooks_d <- stats::cooks.distance(fit)
  cooks_threshold <- 4 / length(cooks_d)
  n_influential <- sum(cooks_d > cooks_threshold)
  influential <- assumption_check(
    "Influential observations",
    ifelse(n_influential == 0, "acceptable", "warning"),
    ifelse(n_influential == 0, "No observations exceed the Cook's distance threshold.", paste0(n_influential, " observation(s) exceed the Cook's distance threshold (4/n); consider inspecting them.")),
    method = "Cook's distance",
    statistic = max(cooks_d),
    details = paste0("Threshold = ", format_stat(cooks_threshold, 4))
  )

  lr_stat <- fit$null.deviance - fit$deviance
  lr_df <- fit$df.null - fit$df.residual
  lr_p <- stats::pchisq(lr_stat, lr_df, lower.tail = FALSE)
  effect <- mcfadden_r2(fit, null_fit)
  omni <- .bt(method = "Logistic regression (likelihood-ratio test)", statistic = lr_stat, parameter = lr_df, p.value = lr_p)
  q <- reg_question(fit, term, refit, "Logistic regression", "likelihood-ratio test", omni, outcome_nm, "log-odds slopes")

  plt <- if (plot) ratio_plot(coefs_log_odds, "Odds ratio, 95% profile CI (log scale)", predictor_nms,
                              unitsx(units, coefs_log_odds$term),
                              subtitle = reg_subtitle(q), labels = labels,
                              unitlabels = unitlabels) else NULL

  out <- new_testflow(
    "logistic_regression",
    "logistic regression",
    outcome_nm,
    paste(predictor_nms, collapse = ", "),
    data = df,
    descriptives = descriptives_categorical(df, outcome_nm),
    assumptions = assumption_checks(check_independence_note(), multicollinearity, influential),
    recommended = list(test = "Logistic regression", rationale = "Binary outcome modeled as a logistic function of the predictors."),
    primary_test = q$primary,
    alternative_tests = c(list(coefficients = coefs_log_odds, odds_ratios = coefs_or, terms = reg_termtab(fit, refit)),
                          q$alt),
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "logistic_regression"
  )
  out$interpretation <- make_report(out, alpha)
  out
}

# Numeric columns among `vars` (factor/character predictors are skipped).
numeric_columns <- function(data, vars) {
  vars[vapply(data[vars], is.numeric, logical(1))]
}

# VIF check that also handles factor terms. For terms with more than one
# degree of freedom, car::vif() returns a GVIF matrix; GVIF^(1/(2*Df)) squared
# puts every term on the usual VIF scale (Fox and Monette, 1992). With
# interactions the VIFs come from the main-effects model refitted by `refit`:
# product terms are collinear with their components by construction.
check_multicollinearity <- function(fit, refit) {
  tt <- stats::terms(fit); ia <- any(attr(tt, "order") > 1)
  main <- attr(tt, "term.labels")[attr(tt, "order") == 1]
  if (length(main) < 2) {
    return(assumption_check("Multicollinearity", "not applicable", "Only one predictor; multicollinearity does not apply."))
  }
  if (ia) fit <- refit(stats::reformulate(main, response = tt[[2]]))
  v <- car::vif(fit)
  if (is.matrix(v)) {
    vifs <- v[, "GVIF^(1/(2*Df))"]^2
    method <- "Generalized variance inflation factor, GVIF^(1/(2*Df)) squared"
  } else {
    vifs <- v
    method <- "Variance inflation factor"
  }
  max_vif <- max(vifs)
  assumption_check(
    "Multicollinearity",
    ifelse(max_vif < 5, "acceptable", "not acceptable"),
    ifelse(max_vif < 5, "Variance inflation factors are all below 5.", "At least one predictor has a variance inflation factor of 5 or higher, indicating multicollinearity."),
    method = method,
    statistic = unname(max_vif),
    details = paste0("Max VIF (", names(vifs)[which.max(vifs)], ") = ", format_stat(max_vif),
                     if (ia) "; main-effects model, product terms skipped (structural collinearity)")
  )
}

# Term labels as text: "a, b x c".
tlab <- function(t) paste(gsub(":", " x ", t, fixed = TRUE), collapse = ", ")

# Formula of `fit` without the `drop` terms (same response and intercept).
reg_drop <- function(fit, drop) {
  tt <- stats::terms(fit); keep <- setdiff(attr(tt, "term.labels"), drop)
  stats::reformulate(if (length(keep)) keep else "1", response = tt[[2]], intercept = attr(tt, "intercept") == 1)
}

# F test (lm) or likelihood-ratio test (other fits) of the `drop` terms: the model against its refit without them.
reg_lr <- function(fit, drop, refit) {
  red <- refit(reg_drop(fit, drop))
  if (identical(class(fit), "lm")) {
    a <- stats::anova(red, fit)
    return(.bt(statistic = a$F[2], parameter = a$Df[2], df.error = a$Res.Df[2], p.value = a[["Pr(>F)"]][2]))
  }
  l1 <- stats::logLik(fit); l0 <- stats::logLik(red)
  st <- 2 * (as.numeric(l1) - as.numeric(l0)); dd <- attr(l1, "df") - attr(l0, "df")
  .bt(statistic = st, parameter = dd, p.value = stats::pchisq(st, dd, lower.tail = FALSE))
}

# One test per term that can be dropped under marginality (as drop1()); for multinomial fits a single-df
# predictor has J - 1 df.
reg_termtab <- function(fit, refit) {
  sc <- stats::drop.scope(stats::terms(fit))
  .as_bt(cbind(.bt(term = sc), do.call(rbind, lapply(sc, function(t) as.data.frame(reg_lr(fit, t, refit))))))
}

# Primary result: the omnibus test, or the test of `term` with the omnibus moved to the alternatives.
reg_question <- function(fit, term, refit, model, test, omni, y, scale, verb = "are associated with") {
  tt <- stats::terms(fit); tl <- attr(tt, "term.labels")
  omni <- add_null_hypothesis(omni, paste0("H0: none of ", tlab(tl), " ", verb, " ", y, " (all ", scale, " equal 0)."))
  if (is.null(term)) return(list(primary = omni, alt = NULL))
  canon <- function(t) vapply(strsplit(t, ":", fixed = TRUE), function(z) paste(sort(z), collapse = ":"), "")
  i <- match(canon(term), canon(tl))
  if (anyNA(i)) stop("`term` not in the model: ", paste(term[is.na(i)], collapse = ", "), ". Terms: ",
                     paste(tl, collapse = ", "), ".", call. = FALSE)
  term <- tl[i]; rest <- setdiff(tl, term); fac <- attr(tt, "factors") > 0
  inside <- rest[vapply(rest, function(k) any(vapply(term, function(d) all(fac[fac[, d], k]), NA)), NA)]
  if (length(inside)) warning("`term` drops ", tlab(term), " while ", tlab(inside), " stays in the model; the test ",
                              "then depends on the coding of the other variable(s).", call. = FALSE)
  pl <- length(term) > 1
  neg <- if (verb == "are associated with") paste(if (pl) "are" else "is", "not associated with") else
    paste(if (pl) "do" else "does", "not", verb)
  h0 <- paste0("H0: ", tlab(term), " ", neg, " ", y, if (length(rest)) paste0(" given ", tlab(rest)),
               " (the ", scale, " of ", tlab(term), " equal 0).")
  pr <- cbind(.bt(method = paste0(model, " (", test, " of ", tlab(term), ")")), as.data.frame(reg_lr(fit, term, refit)))
  list(primary = add_null_hypothesis(.as_bt(pr), h0), alt = list(omnibus = omni), lab = tlab(term))
}

reg_subtitle <- function(q) {
  paste0("Likelihood-ratio test", if (length(q$lab)) paste(" of", q$lab), ", ", pstr(q$primary$p.value))
}

# Interaction coefficients get the product of the units of their numeric components (5 x 5 = 25).
unitsx <- function(units, coefs) {
  ia <- unique(grep(":", coefs, value = TRUE, fixed = TRUE))
  if (!length(units) || !length(ia)) return(units)
  u <- vapply(strsplit(ia, ":", fixed = TRUE), function(p) prod(ifelse(p %in% names(units), units[p], 1)), 1)
  c(units, stats::setNames(u, ia)[u != 1])
}

# McFadden's pseudo R squared, without a magnitude label: its scale is far below eta squared.
mcfadden_r2 <- function(fit, null_fit) {
  .bt(name = "McFadden's pseudo R squared", magnitude = NA_character_,
      estimate = 1 - as.numeric(stats::logLik(fit)) / as.numeric(stats::logLik(null_fit)))
}
