#' Format a p-value
#' @noRd
format_p <- function(p, digits = 3) {
  ifelse(
    is.na(p), NA_character_,
    ifelse(
      p < 10^-digits,
      paste0("<", formatC(10^-digits, format = "f", digits = digits)),
      formatC(p, format = "f", digits = digits)
    )
  )
}

# p-value in running text, APA style: "p < .001", "p = .143", "p = 1.000". Tables keep format_p().
pstr <- function(p) {
  s <- sub("0.", ".", format_p(p), fixed = TRUE)
  ifelse(is.na(p), "p not computable", ifelse(startsWith(s, "<"), paste("p <", substring(s, 2)), paste("p =", s)))
}

# Symbol of the test statistic, from the name of the test that was run. First match wins.
STAT_SYMBOL <- c(
  "permutation|bootstrap|sign test|binomial|exact" = "statistic",
  "signed-rank" = "V", "rank-sum" = "W", "cochran q" = "Q", "spearman" = "S",
  "kendall|delong|kappa|roc / auc|wald z" = "z",
  "anova|f-test|linear regression|intraclass" = "F",
  "chi-?sq|kruskal|friedman|mcnemar|log-rank|likelihood-ratio|logistic|cox|trend|haenszel|proportion test" = "chi-square",
  "t-test|t test|welch t|pearson|brunner|bland-altman" = "t"
)
stat_symbol <- function(method) {
  hit <- vapply(names(STAT_SYMBOL), grepl, logical(1), x = tolower(method))
  if (any(hit)) STAT_SYMBOL[[which(hit)[1]]] else "statistic"
}

# Whole degrees of freedom print as integers, fractional ones (Welch) with 2 decimals.
format_df <- function(df) ifelse(abs(df - round(df)) < 1e-8, formatC(df, format = "d", big.mark = ""), format_stat(df))

# "t(33.10) = 1.50", "F(4, 760.67) = 1.49", "W = 267.50"
stat_text <- function(symbol, stat, df = NULL) {
  df <- df[!is.na(df)]
  paste0(symbol, if (length(df)) paste0("(", paste(format_df(df), collapse = ", "), ")"), " = ", format_stat(stat))
}

#' Format a statistic
#' @noRd
format_stat <- function(x, digits = 2) {
  ifelse(is.na(x), NA_character_, formatC(x, format = "f", digits = digits))
}

#' Classify Cohen's d magnitude
#' @noRd
magnitude_cohens_d <- function(d) {
  ad <- abs(d)
  as.character(cut(
    ad, breaks = c(-Inf, 0.2, 0.5, 0.8, Inf),
    labels = c("negligible", "small", "moderate", "large"), right = FALSE
  ))
}

#' Classify eta squared magnitude
#' @noRd
magnitude_eta2 <- function(eta2) {
  as.character(cut(
    eta2, breaks = c(-Inf, 0.01, 0.06, 0.14, Inf),
    labels = c("negligible", "small", "moderate", "large"), right = FALSE
  ))
}

#' Classify Cramer's V magnitude
#' @noRd
magnitude_cramers_v <- function(v) {
  as.character(cut(
    v, breaks = c(-Inf, 0.1, 0.3, 0.5, Inf),
    labels = c("negligible", "small", "moderate", "large"), right = FALSE
  ))
}

#' Classify a correlation magnitude on the Pearson scale (Cohen, 1988: 0.1, 0.3, 0.5)
#'
#' Kendall's tau is first mapped to the Pearson scale with r = sin(pi * tau / 2) (Greiner's
#' relation under bivariate normality); Spearman's rho is used as is.
#' @noRd
magnitude_r <- function(r, method = "pearson") {
  r <- abs(r)
  if (identical(method, "kendall")) r <- sin(pi * r / 2)
  as.character(cut(
    r, breaks = c(-Inf, 0.1, 0.3, 0.5, Inf),
    labels = c("negligible", "small", "moderate", "large"), right = FALSE
  ))
}

#' Classify Kendall's W (Friedman, Cochran Q) or a rank-biserial r on the 0.1, 0.3, 0.5 scale
#' @noRd
magnitude_w <- function(w) {
  as.character(cut(
    abs(w), breaks = c(-Inf, 0.1, 0.3, 0.5, Inf),
    labels = c("negligible", "small", "moderate", "large"), right = FALSE
  ))
}

#' Classify AUC magnitude (Hosmer, Lemeshow & Sturdivant, 2013, p. 177)
#' @noRd
magnitude_auc <- function(auc) {
  a <- ifelse(is.na(auc), NA_real_, pmax(auc, 1 - auc))
  as.character(cut(
    a, breaks = c(-Inf, 0.7, 0.8, 0.9, Inf),
    labels = c("no better than chance / poor", "acceptable", "excellent", "outstanding"), right = FALSE
  ))
}

#' Classify Cohen's kappa magnitude (Landis & Koch, 1977)
#' @noRd
magnitude_kappa <- function(kappa) {
  as.character(cut(
    kappa, breaks = c(-Inf, 0, 0.21, 0.41, 0.61, 0.81, Inf),
    labels = c("poor", "slight", "fair", "moderate", "substantial", "almost perfect"), right = FALSE
  ))
}

#' Classify ICC magnitude (Koo & Li, 2016)
#' @noRd
magnitude_icc <- function(icc) {
  as.character(cut(
    icc, breaks = c(-Inf, 0.5, 0.75, 0.9, Inf),
    labels = c("poor", "moderate", "good", "excellent"), right = FALSE
  ))
}

balance_decision <- function(x) with(x$primary_test, paste0(
  n_above, " of ", n_covariates, " covariates above the threshold of ", threshold, "."))

significance_decision <- function(p, alpha = 0.05) {
  if (is.na(p)) {
    "No decision because the p-value is unavailable."
  } else if (p < alpha) {
    "Statistically significant at the chosen alpha level."
  } else {
    "Not statistically significant at the chosen alpha level."
  }
}
