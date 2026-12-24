testflow
================

<img src="man/figures/logo.png" align="right" height="139" alt="testflow hex logo: a yellow gentian" />

[![CRAN
status](https://www.r-pkg.org/badges/version/testflow)](https://CRAN.R-project.org/package=testflow)
[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
![R \>= 4.1.0](https://img.shields.io/badge/R-%3E%3D%204.1.0-blue.svg)

`testflow` helps choose, run, and report common statistical tests from
the study design. The package returns a consistent object with
assumptions, the test and the reason for it, the null hypothesis, the
result, an effect size when appropriate, a plain-language report, and an
optional plot.

The guiding idea is:

``` r
testflow = design + assumptions + test + effect size + report + plot
```

## About

`testflow` is an R package for teaching and applied statistical
workflows. It keeps the statistical question organized around the study
design, then combines assumption checks, test selection, effect sizes,
visual diagnostics, and ready-to-use reporting in one object.

It is designed for analysts, students, and instructors who want a
reproducible path from a data question to a statistical test, a plot,
and a concise written interpretation.

## Installation

Install the released version from CRAN:

``` r
install.packages("testflow")
```

Or install the development version from GitHub:

``` r
install.packages("remotes")
remotes::install_github("ielbadisy/testflow")
```

## Quick Start

``` r
library(testflow)

cardio <- makecardiodata()

res <- testtwogroups(sbp_3m ~ sex, data = cardio, plot = TRUE)
res
#> Two Independent Groups
#> 
#> Outcome: sbp_3m
#> Group: sex
#> 
#> Assumptions
#> * Independence of observations: assumed: Assumed from study design.
#> * Normality: sbp_3m (female): acceptable: Approximate normality looks reasonable. (method=Shapiro-Wilk; statistic=0.99; p = .913)
#> * Normality: sbp_3m (male): acceptable: Approximate normality looks reasonable. (method=Shapiro-Wilk; statistic=0.98; p = .233)
#> * Variance homogeneity: acceptable: Variance homogeneity looks reasonable. (method=Levene test; statistic=1.57; p = .211)
#> * Extreme outliers: warning: 4 potential outlier(s) flagged by IQR. (IQR rule, n = 4)
#> * Variance ratio check: acceptable: Variance ratio looks reasonable. (method=F-test (var.test); statistic=1.27; p = .271)
#> 
#> Recommended test
#> Welch t-test
#> Fixed test (method = "welch"), not chosen from the data; pre-tests are descriptive only.
#> 
#> Result
#> H0: the population mean of sbp_3m is equal across levels of sex.
#> t(177.95) = -1.93, p = .056, 95% CI [-11.18, 0.13]
#> 
#> Effect size
#> Cohen's d: -0.29 [-0.58, 0.01], small
#> Hedges' g: -0.28 [-0.58, 0.01], small
#> 
#> Report
#> The two independent groups workflow for sbp_3m did not show a statistically significant result using Welch t-test, t(177.95) = -1.93, p = .056. The 95% confidence interval was [-11.18, 0.13]. The effect size was small (Cohen's d = -0.29, 95% CI [-0.58, 0.01]). H0: the population mean of sbp_3m is equal across levels of sex.
```

``` r
report(res)
#> [1] "The two independent groups workflow for sbp_3m did not show a statistically significant result using Welch t-test, t(177.95) = -1.93, p = .056. The 95% confidence interval was [-11.18, 0.13]. The effect size was small (Cohen's d = -0.29, 95% CI [-0.58, 0.01]). H0: the population mean of sbp_3m is equal across levels of sex."
as.data.frame(res)
#>     workflow                 design outcome group recommended_test
#> 1 two_groups two independent groups  sbp_3m   sex     Welch t-test
#>                                                    null_hypothesis statistic
#> 1 H0: the population mean of sbp_3m is equal across levels of sex. -1.926842
#>         df df2          p  conf.low conf.high effect_size effect_size_name
#> 1 177.9537  NA 0.05559235 -11.17773 0.1333862  -0.2856167        Cohen's d
#>   effect_size_magnitude
#> 1                 small
#>                                                   decision
#> 1 Not statistically significant at the chosen alpha level.
```

``` r
plot(res)
```

![](README_files/figure-gfm/quick-start-plot-1.png)<!-- -->

Printed results use `cli` styling in interactive R sessions. GitHub
strips terminal colors, but the structure is the same in the console. To
control colors explicitly, use:

``` r
options(testflow.cli_colors = FALSE)
options(testflow.cli_colors = TRUE)
```

## Complete Workflow

A typical analysis starts with the study question, which fixes the test.
The assumption checks describe the data. The returned object gives the
report, the tidy result, and the plot.

``` r
paired <- testpaired(sbp_3m ~ sbp_baseline, data = cardio, plot = TRUE)

paired
#> Paired Measurements
#> 
#> Outcome: sbp_3m - sbp_baseline
#> 
#> Assumptions
#> * Independence of observations: assumed: Paired observations from the same subjects are assumed by design.
#> * Normality: diff: acceptable: Approximate normality looks reasonable. (method=Shapiro-Wilk; statistic=0.99; p = .557)
#> * Symmetry of paired differences: acceptable: The deviations from the reference value look approximately symmetric. (method=Cabilio-Masaro test; statistic=0.47; p = .635)
#> * Extreme outliers: warning: 1 potential outlier(s) flagged by IQR. (IQR rule, n = 1)
#> 
#> Recommended test
#> Paired t-test
#> Fixed test (method = "t"), not chosen from the data; pre-tests are descriptive only.
#> 
#> Result
#> H0: the mean paired difference (sbp_3m - sbp_baseline) equals 0.
#> t(179) = -9.20, p < .001, 95% CI [-9.53, -6.16]
#> 
#> Effect size
#> Cohen's dz: -0.69, moderate
#> 
#> Report
#> The paired measurements workflow for sbp_3m - sbp_baseline showed a statistically significant result using Paired t-test, t(179) = -9.20, p < .001. The 95% confidence interval was [-9.53, -6.16]. The effect size was moderate (Cohen's dz = -0.69). H0: the mean paired difference (sbp_3m - sbp_baseline) equals 0.
report(paired)
#> [1] "The paired measurements workflow for sbp_3m - sbp_baseline showed a statistically significant result using Paired t-test, t(179) = -9.20, p < .001. The 95% confidence interval was [-9.53, -6.16]. The effect size was moderate (Cohen's dz = -0.69). H0: the mean paired difference (sbp_3m - sbp_baseline) equals 0."
as.data.frame(paired)
#>   workflow              design               outcome group recommended_test
#> 1   paired paired measurements sbp_3m - sbp_baseline  <NA>    Paired t-test
#>                                                    null_hypothesis statistic
#> 1 H0: the mean paired difference (sbp_3m - sbp_baseline) equals 0. -9.203747
#>    df df2           p  conf.low conf.high effect_size effect_size_name
#> 1 179  NA 9.04155e-17 -9.526312 -6.162577  -0.6860068       Cohen's dz
#>   effect_size_magnitude                                             decision
#> 1              moderate Statistically significant at the chosen alpha level.
```

``` r
plot(paired)
```

![](README_files/figure-gfm/complete-workflow-plot-1.png)<!-- -->

## Plot Gallery

Different designs produce different visual summaries. These examples use
the same teaching dataset so the function call, statistical result, and
plot stay together.

``` r
groups <- testgroups(sbp_3m ~ treatment, data = cardio, plot = TRUE)
repeated <- testrepeated(cardio, c(sbp_baseline, sbp_3m, sbp_6m), id = id, plot = TRUE)
correlation <- testcorrelation(sbp_3m ~ age, data = cardio, plot = TRUE)
cor_matrix <- suppressWarnings(testcorrelationmatrix(cardio, c(age, sbp_3m, ldl), plot = TRUE))
categorical <- testcategorical(treatment ~ controlled_3m, data = cardio, plot = TRUE)
outliers <- suppressWarnings(testoutliers(c(sbp_3m, ldl, crp), data = cardio, plot = TRUE))
```

### More Than Two Groups

``` r
plot(groups)
```

![](README_files/figure-gfm/groups-plot-1.png)<!-- -->

You can keep the default plot style while changing labels:

``` r
plot(
  groups,
  title = "Systolic blood pressure by treatment",
  subtitle = "The test and p-value are still available in the result object",
  caption = "Teaching dataset generated by makecardiodata()"
)
```

### Repeated Measurements

``` r
plot(repeated)
```

![](README_files/figure-gfm/repeated-plot-1.png)<!-- -->

### Correlation

``` r
plot(correlation)
```

![](README_files/figure-gfm/correlation-plot-1.png)<!-- -->

### Correlation Matrix

Cell labels show the pairwise correlation coefficient (`r`).

``` r
plot(cor_matrix)
```

![](README_files/figure-gfm/correlation-matrix-labeled-plot-1.png)<!-- -->

### Categorical Association

``` r
plot(categorical)
```

![](README_files/figure-gfm/categorical-plot-1.png)<!-- -->

### Outlier Screening

For IQR screening, points below `Q1 - 1.5 x IQR` or above
`Q3 + 1.5 x IQR` are flagged. The dashed lines show those fences and red
points are detected outliers.

``` r
plot(outliers)
```

![](README_files/figure-gfm/outlier-plot-1.png)<!-- -->

## Summary Tables

`sumtab()` creates descriptive tables and can add p-values. Numeric
variables use the Welch test unless `method` says otherwise.

``` r
sumtab(~ age + sex + sbp_3m | treatment, cardio, p_value = TRUE)
#>  variable  level                         Overall (n = 180)                      usual care (n = 55)                       lifestyle (n = 71)                      medication (n = 54) p.value                            test
#>       age   <NA>     57.9 (10.7); 58.0 [51.0, 64.2]; n=180     56.3 (10.0); 56.0 [51.0, 61.0]; n=55     59.4 (10.4); 60.0 [52.0, 67.0]; n=71     57.6 (11.7); 57.5 [50.0, 64.0]; n=54   0.227                     Welch ANOVA
#>       sex female                                96 (53.3%)                               32 (58.2%)                               39 (54.9%)                               25 (46.3%)   0.435 Chi-square test of independence
#>       sex   male                                84 (46.7%)                               23 (41.8%)                               32 (45.1%)                               29 (53.7%)    <NA>                            <NA>
#>    sbp_3m   <NA> 139.3 (19.5); 139.8 [127.5, 151.0]; n=180 144.1 (19.3); 146.0 [132.8, 152.7]; n=55 140.1 (18.2); 139.4 [132.4, 150.9]; n=71 133.5 (20.1); 135.4 [119.1, 148.2]; n=54   0.021                     Welch ANOVA
```

## Sample Size Planning

`testflow` now includes planning functions for common sample-size
problems. The API is organized by endpoint family, design, and
objective:

``` r
samplesize(
  endpoint = "continuous",
  design = "parallel",
  objective = "superiority",
  delta = 5,
  sd = 10,
  alpha = 0.05,
  power = 0.90
)
```

Current helpers:

``` r
samplesizecontinuous()
samplesizebinary()
samplesizesurvival()
samplesizeordinal()
samplesizeanova()
samplesizecochranq()
samplesizemultinomial()
samplesizekappa()
samplesizeauc()
samplesizeicc()
samplesizebioequivalence()
powerbioequivalence()
samplesizeprecision()
samplesizeadjustdropout()
samplesizeclusteradjust()
samplesizesequential()
```

Supported planning settings:

| Endpoint                    | Supported design(s)                        | Supported objective(s)                                   | Formula family                                                                         |
|-----------------------------|--------------------------------------------|----------------------------------------------------------|----------------------------------------------------------------------------------------|
| Continuous                  | parallel, paired, repeated(2+ time points) | superiority, non-inferiority, equivalence                | normal-approximation formulas for mean difference and repeated-measures approximations |
| Binary                      | parallel, paired, repeated(2 time points)  | superiority, non-inferiority, equivalence                | risk-difference planning and discordant-pair planning                                  |
| Survival                    | parallel, equal or unequal allocation      | superiority, non-inferiority, equivalence                | event-based proportional hazards planning, optional uniform-accrual adjustment         |
| Ordinal                     | parallel                                   | superiority                                              | Noether approximation                                                                  |
| Continuous, k groups        | k independent groups                       | superiority (one-way ANOVA)                              | noncentral F                                                                           |
| Binary, k repeated measures | k repeated measures                        | equal proportions (Cochran's Q)                          | noncentral chi-square                                                                  |
| Diagnostic AUC              | cases and controls                         | CI half-width or H0: AUC = AUC0                          | Hanley-McNeil or binormal variance                                                     |
| Bioequivalence              | crossover, parallel                        | equivalence (TOST)                                       | iterative TOST or normal approximation, log scale                                      |
| Precision                   | one-sample, two-sample, log-OR             | CI half-width (no power/objective)                       | continuous and binary CI-width formulas                                                |
| Group sequential            | any (normal test statistic)                | superiority (one- or two-sided), optional futility bound | O'Brien-Fleming, Pocock, Lan-DeMets spending; recursive numerical integration          |

Example:

``` r
paired_ss <- samplesizecontinuous(
  design = "paired",
  objective = "superiority",
  delta = 5,
  sd_diff = 10,
  alpha = 0.05,
  power = 0.90
)

paired_ss
plot(paired_ss)
plot(paired_ss, type = "summary")

repeated_ss <- samplesizecontinuous(
  design = "repeated",
  n_time = 4,
  correlation = 0.5,
  objective = "superiority",
  delta = 5,
  sd_diff = 10,
  alpha = 0.05,
  power = 0.90
)

repeated_ss
plot(repeated_ss)
plot(repeated_ss, type = "curve")

# Power of a 2x2 crossover bioequivalence study at given sizes
powerbioequivalence(n = c(24, 36, 48), gmr = 0.95, cv_within = 0.30)

# Three-look group sequential version of a fixed design with n = 170
seq_ss <- samplesizesequential(k = 3, boundary = "ldobf", n_fixed = 170)
seq_ss
plot(seq_ss)
```

The formulas and reporting language are based on:

Julious, S. A. (2010). *Sample Sizes for Clinical Trials*. Chapman &
Hall/CRC.

## Common Workflows

Use formulas when there is an outcome and a grouping, predictor, or
repeated measure structure. Use tidyselect-style column selection for
multi-column workflows such as repeated measures, correlation matrices,
and outlier screens.

``` r
testonesample(cardio, sbp_3m, mu = 140)
testtwogroups(sbp_3m ~ sex, data = cardio)
testpaired(sbp_3m ~ sbp_baseline, data = cardio)
testgroups(sbp_3m ~ treatment, data = cardio)
testfactorial(sbp_3m ~ sex * treatment, data = cardio)
testrepeated(cardio, c(sbp_baseline, sbp_3m, sbp_6m), id = id)
testcategorical(treatment ~ controlled_3m, data = cardio)
testpairedcategorical(cardio, controlled_baseline, controlled_3m)
testrepeatedcategorical(cardio, c(controlled_baseline, controlled_3m, controlled_6m))
testproportion(cardio, controlled_3m, success = "yes", p = 0.5)
testmultinomial(cardio, treatment)
testcorrelation(sbp_3m ~ age, data = cardio)
testcorrelationmatrix(cardio, c(age, sbp_3m, ldl))
testoutliers(c(sbp_3m, ldl, crp), data = cardio)
testbalance(controlled_3m ~ age + sex + sbp_baseline, data = cardio)
testpropensity(sbp_6m ~ smoker, data = cardio, ps = ~ age + sex + diabetes + sbp_baseline)
sumtab(~ age + sex + sbp_3m | treatment, cardio, p_value = TRUE)
```

## What Is Implemented

The test is fixed by default: Welch for independent groups, t-test for
one sample and paired data, repeated-measures ANOVA, and Pearson
correlation. The argument `method` fixes another test, and
`method = "auto"` picks it from the assumption checks.

| Study design                                | Main function                          | Tests considered                                                                                              |
|---------------------------------------------|----------------------------------------|---------------------------------------------------------------------------------------------------------------|
| Summary table                               | `sumtab()`                             | Student t-test, Welch t-test, Wilcoxon rank-sum, ANOVA, Welch ANOVA, Kruskal-Wallis, chi-square, Fisher exact |
| One numeric sample                          | `testonesample()`                      | one-sample t-test, Wilcoxon signed-rank, sign test                                                            |
| Two independent groups                      | `testtwogroups()`                      | Student t-test, Welch t-test, Wilcoxon rank-sum                                                               |
| Paired numeric measurements                 | `testpaired()`                         | paired t-test, Wilcoxon signed-rank, sign test                                                                |
| More than two groups                        | `testgroups()`                         | one-way ANOVA, Welch ANOVA, Kruskal-Wallis, post hoc comparisons                                              |
| Factorial numeric design                    | `testfactorial()`                      | factorial ANOVA with main effects and interactions                                                            |
| Repeated numeric measurements               | `testrepeated()`, `testrepeatedlong()` | repeated-measures ANOVA, Friedman test, paired post hoc tests                                                 |
| Two categorical variables                   | `testcategorical()`                    | chi-square independence test, Fisher exact test                                                               |
| Paired categorical measurements             | `testpairedcategorical()`              | McNemar test                                                                                                  |
| Repeated categorical measurements           | `testrepeatedcategorical()`            | Cochran Q test, pairwise McNemar tests                                                                        |
| One proportion                              | `testproportion()`                     | exact binomial test, one-sample proportion test                                                               |
| Multinomial categories                      | `testmultinomial()`                    | chi-square goodness-of-fit, pairwise binomial checks                                                          |
| Two numeric variables                       | `testcorrelation()`                    | Pearson, Spearman, Kendall                                                                                    |
| Correlation matrix                          | `testcorrelationmatrix()`              | pairwise Pearson, Spearman, or Kendall correlations                                                           |
| Outlier screening                           | `testoutliers()`                       | IQR rule, Mahalanobis distance                                                                                |
| Equivalence or non-inferiority, two groups  | `testequivalence()`                    | TOST or one-sided test for means (Welch, Student) or proportions (Wald z)                                     |
| Average bioequivalence                      | `testbioequivalence()`                 | TOST on the log scale, 2x2 crossover or parallel design                                                       |
| Covariate balance                           | `testbalance()`                        | standardised mean differences before and after weighting (no test)                                            |
| Treatment effect after a propensity score   | `testpropensity()`                     | weighting (ATE, ATT, overlap) with M-estimation SE, 1:1 matching with paired SE, stratification               |
| Continuous outcome, multiple predictors     | `testlinearregression()`               | ordinary least squares, overall F-test                                                                        |
| Binary outcome, multiple predictors         | `testlogisticregression()`             | logistic regression, likelihood-ratio test                                                                    |
| Time-to-event outcome, two groups           | `testsurvival()`                       | Kaplan-Meier, log-rank test                                                                                   |
| Time-to-event outcome, multiple predictors  | `testcox()`                            | Cox proportional hazards regression, likelihood-ratio test                                                    |
| Diagnostic test vs. gold standard           | `testdiagnostic()`                     | sensitivity, specificity, predictive values, likelihood ratios                                                |
| Continuous biomarker vs. binary outcome     | `testroc()`                            | ROC curve, AUC, Youden's J                                                                                    |
| Two raters, categorical                     | `testagreement()`                      | Cohen's kappa                                                                                                 |
| Multiple raters or measurements, continuous | `testicc()`                            | intraclass correlation coefficient                                                                            |

Effect-size formulas are documented in
`vignettes/effect-size-formulas.Rmd`.

## Citation

``` r
citation("testflow")
#> To cite testflow in publications, use:
#> 
#>   El Badisy I (2026). _testflow: A Workflow for Statistical Testing and
#>   Interpretation_. <https://CRAN.R-project.org/package=testflow>.
#> 
#> A BibTeX entry for LaTeX users is
#> 
#>   @Manual{,
#>     title = {testflow: A Workflow for Statistical Testing and Interpretation},
#>     author = {Imad {El Badisy}},
#>     year = {2026},
#>     url = {https://CRAN.R-project.org/package=testflow},
#>   }
```

## References

Bartlett, M. S. (1937). Properties of sufficiency and statistical tests.
*Proceedings of the Royal Society of London. Series A, Mathematical and
Physical Sciences, 160*(901), 268-282.

Clopper, C. J., & Pearson, E. S. (1934). The use of confidence or
fiducial limits illustrated in the case of the binomial. *Biometrika,
26*(4), 404-413.

Cochran, W. G. (1950). The comparison of percentages in matched samples.
*Biometrika, 37*(3/4), 256-266.

Cohen, J. (1988). *Statistical power analysis for the behavioral
sciences* (2nd ed.). Lawrence Erlbaum Associates.

Cramer, H. (1946). *Mathematical methods of statistics*. Princeton
University Press.

Dunn, O. J. (1964). Multiple comparisons using rank sums.
*Technometrics, 6*(3), 241-252.

Fisher, R. A. (1925). *Statistical methods for research workers*. Oliver
and Boyd.

Friedman, M. (1937). The use of ranks to avoid the assumption of
normality implicit in the analysis of variance. *Journal of the American
Statistical Association, 32*(200), 675-701.

Kendall, M. G. (1938). A new measure of rank correlation. *Biometrika,
30*(1/2), 81-93.

Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion
variance analysis. *Journal of the American Statistical Association,
47*(260), 583-621.

Levene, H. (1960). Robust tests for equality of variances. In I. Olkin,
S. G. Ghurye, W. Hoeffding, W. G. Madow, & H. B. Mann (Eds.),
*Contributions to probability and statistics: Essays in honor of Harold
Hotelling* (pp. 278-292). Stanford University Press.

Mahalanobis, P. C. (1936). On the generalized distance in statistics.
*Proceedings of the National Institute of Sciences of India, 2*(1),
49-55.

Mann, H. B., & Whitney, D. R. (1947). On a test of whether one of two
random variables is stochastically larger than the other. *The Annals of
Mathematical Statistics, 18*(1), 50-60.

McNemar, Q. (1947). Note on the sampling error of the difference between
correlated proportions or percentages. *Psychometrika, 12*(2), 153-157.

Pearson, K. (1895). Notes on regression and inheritance in the case of
two parents. *Proceedings of the Royal Society of London, 58*, 240-242.

Pearson, K. (1900). On the criterion that a given system of deviations
from the probable in the case of a correlated system of variables is
such that it can be reasonably supposed to have arisen from random
sampling. *The London, Edinburgh, and Dublin Philosophical Magazine and
Journal of Science, 50*(302), 157-175.

Shapiro, S. S., & Wilk, M. B. (1965). An analysis of variance test for
normality (complete samples). *Biometrika, 52*(3/4), 591-611.

Spearman, C. (1904). The proof and measurement of association between
two things. *The American Journal of Psychology, 15*(1), 72-101.

Student. (1908). The probable error of a mean. *Biometrika, 6*(1), 1-25.

Tukey, J. W. (1949). Comparing individual means in the analysis of
variance. *Biometrics, 5*(2), 99-114.

Welch, B. L. (1947). The generalization of Student's problem when
several different population variances are involved. *Biometrika,
34*(1/2), 28-35.

Wilcoxon, F. (1945). Individual comparisons by ranking methods.
*Biometrics Bulletin, 1*(6), 80-83.
