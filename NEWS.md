# testflow 1.4.7

* The 34 underscore names of the CRAN release 1.0.5 (`test_two_groups()`, `sample_size()`, `report_test()`, ...)
  work again, with a deprecation warning that gives the new name. They were removed in 1.2.1, before any CRAN release
  had announced the change. They will be removed after one CRAN release.
* `sample_size_adjust_dropout()` and `sample_size_cluster_adjust()` still return plain numbers; the new names
  return a planning object.

## Coming from 1.0.5: results that can differ

The old names use the defaults of the new functions, so the same call can run another test:

| Function | Default in 1.0.5 | Default now | To get the old behaviour |
|---|---|---|---|
| `testtwogroups()`, `testgroups()` | chosen from the data | Welch | `method = "auto"` |
| `testonesample()`, `testpaired()` | chosen from the data | t test | `method = "auto"` |
| `testrepeated()`, `testrepeatedlong()` | chosen from the data | repeated-measures ANOVA | `method = "auto"` |
| `testcorrelation()` | chosen from the data | Pearson | `method = "auto"` |
| `testcorrelationmatrix()` | Spearman | Pearson | `method = "spearman"` |
| `testroc()` | Hanley-McNeil standard error | DeLong standard error | `method = "hanley"` |

`samplesizesurvival()` without `survival_a` gives the number of events only (`n_total` is `NA`).
`samplesizebioequivalence()` rounds a crossover total up to an even number (for example 38 instead of 37).

# testflow 1.4.6

* Transformations in a formula, such as `log(y) ~ g` or `y ~ factor(g, levels = c("b", "a"))`, are now applied by
  every function that takes a formula. They were silently ignored, so earlier results from such calls can be wrong:
    * The test itself used the raw columns in `testtwogroups()`, `testgroups()`, `testdunn()`, `testcorrelation()`,
      `testcategorical()`, `testtrend()`, `testpaired()`, `testpermutation()`, `testbootstrap()`,
      `teststratified()`, `testpropensity()` and `sumtab()`, and for the group in `testbalance()`.
    * In `testfactorial()` and the linear, logistic, ordinal and multinomial regressions, the model was right for a
      transformed outcome, but the outcome label and the descriptives (and in some cases plots and assumption checks)
      used the raw outcome. A transformed numeric factor in `testfactorial()` failed.
    * `testsurvival()` could attach the wrong group labels, and so reverse the direction of the hazard ratio, when
      the group was releveled inside the formula. `testsurvival()` and `testcox()` now accept calls inside `Surv()`,
      such as `Surv(days / 365, status == 2)`.

  Calls with plain column names are unchanged.
* On the right-hand side, `y ~ x / 2` or `y ~ a + b` now stops in functions that take a single variable, instead of
  using the first one or ignoring the arithmetic; write `I(x / 2)`.
* `testsurvival()` and the Tukey post-hoc of `testgroups()` no longer fail when the group column has a
  non-syntactic name such as `my group`.

# testflow 1.4.5

* New `testbioequivalence()`: average bioequivalence analysis for a 2x2 crossover or a parallel study, the
  counterpart of `samplesizebioequivalence()` and `powerbioequivalence()`. It takes the outcome on its original scale
  and gives the ratio of geometric means (test / reference) with its 90% CI against 0.80 to 1.25, both one-sided
  tests, the period and sequence effects of a crossover, and the CV (`$cv`) for planning the next study. Checked
  against `lm()`, `t.test()` and `PowerTOST`.

# testflow 1.4.4

* `testequivalence()`: a transformation in the formula, such as `log(auc) ~ arm`, is now applied. It was silently
  ignored and the raw outcome was tested, so earlier results from such a call are wrong. Calls with plain column
  names are unchanged.

# testflow 1.4.3

* New `testpropensity()`: tests a treatment effect after a propensity score, by weighting (ATE, ATT or overlap
  weights), 1:1 nearest-neighbour matching on the logit score with a caliper, or stratification. The standard error
  matches the adjustment: M-estimation that carries the estimated propensity score for weighting, pairs as the unit
  after matching, pooled within-stratum variances for stratification. The naive standard errors are shown next to
  it, with overlap, extreme-weight and balance checks (via `testbalance()`). Numeric outcomes give a difference in
  means, binary outcomes a risk difference, risk ratio or odds ratio, and `Surv()` outcomes a hazard ratio. Checked
  against `PSweight`, `MatchIt`, `sandwich` and `survival`.

# testflow 1.4.2

* New `testbalance()`: covariate balance between two groups before and after weighting or matching. It gives the
  standardised mean difference of each covariate, variance ratios, the effective sample size of each group and a love
  plot. The weights come from the user and no p-value is given. Checked against `cobalt`.
* `sumtab(smd = TRUE)`: a covariate that is constant, or whose levels are not shared by the groups, gives an SMD of 0
  or `Inf` (it gave `NaN` or an error).

# testflow 1.4.1

* `testdiagnostic(primary = "targets")`: each row of `$primary_test` now carries its own effect size (sensitivity, specificity); the specificity row showed the sensitivity.

# testflow 1.4.0

## New functions

* `samplesizeanova()`: one-way ANOVA with `k` equal groups, effect as Cohen's `f` or group `means` + common `sd`;
  noncentral F (same n as `pwr::pwr.anova.test()` and `stats::power.anova.test()`).
* `samplesizecochranq()`: subjects for Cochran's Q over `k` binary repeated measures, from the expected
  proportions and a common `correlation` or the mean pairwise `discordance`; noncentral chi-square approximation,
  checked by simulation against `testrepeatedcategorical()`.
* `samplesizeauc()`: AUC precision (CI half-width) or power for `H0: AUC = auc0`, Hanley-McNeil or binormal
  (Obuchowski) variance, controls per case (`ratio`) or unselected sampling (`prevalence`).

## New arguments

* `samplesizesurvival(allocation =)`: unequal allocation (n_B / n_A) in the Schoenfeld and Freedman formulas and
  the non-inferiority / equivalence approximations (it used to stop unless 1).
* `testsurvival(timepoint =, method = c("linear", "cloglog"))`: test of equal Kaplan-Meier survival at a fixed
  time (Greenwood variance) as the primary result, with the survival difference and its CI as effect size,
  `H0: S1(t) = S2(t)`, the log-rank test in `$alternative_tests$logrank` and a dashed line at t on the plot.
* `samplesizekappa(weights = c("unweighted", "linear", "quadratic"))`: weighted kappa for ordered categories
  (Fleiss-Cohen-Everitt variance, as `vcd::Kappa()`).
* `testdiagnostic(primary = c("accuracy", "targets"))`: with `se0` and/or `sp0`, `"targets"` makes the target
  tests the primary result; with both targets the p-values are Holm-adjusted.

## Improvements

* `testmultinomial()`: Cohen's w has a confidence interval (noncentral chi-square inversion, as
  `effectsize::cohens_w(alternative = "two.sided")`).
* `testcategorical()`: new `$alternative_tests$cohens_w` (w with its CI) for every table; Cramer's V has a CI
  (printed and in the report for tables larger than 2 x 2).
* `testdiagnostic()` with both `se0` and `sp0`: the targets table, `summary()` and `report()` add Holm-adjusted
  p-values.

# testflow 1.3.1

## Breaking changes

* `samplesizeadjustdropout()` returns a `sample_size` object (evaluable `n`, dropout-adjusted `n_per_group` and
  `n_total`, inputs, report sentence, print/summary/plot/report methods) instead of a bare integer; the old value
  is `x$n_total`. It accepts a planning object (its `n_per_group` is inflated), as `samplesizeclusteradjust()`
  does, or one number per group.

## Bug fixes

* `testequivalence()` with one infinite bound (non-inferiority, e.g. `lower = -8, upper = Inf`) no longer lists
  an empty "upper bound Inf" row of `NA`s: `$alternative_tests$one_sided`, `print()` and `summary()` keep only the
  one-sided test that is run.
* `testdiagnostic(se0 =, sp0 =)`: the target tests are now shown by `print()` (a "Target tests" block),
  `summary()` (one line per target) and `report()`. The accuracy test stays the primary result.

# testflow 1.3.0

## Breaking changes

* Sign conventions: `testbootstrap()` and `testpermutation()` report first level minus second (or first / second),
  like `testtwogroups()`; `testpermutation(alternative = "greater")` means larger values in the first level. Post
  hoc tables of `testgroups()`, `testrepeated()` and `testrepeatedlong()` report every estimate and signed
  statistic as group1 minus group2 (p values unchanged), and the post hoc plot labels pairs "group1 - group2".
* `samplesizeclusteradjust()` returns a `sample_size_cluster` object (design effect, n and clusters per arm,
  report, plot) instead of a bare integer; the old value is `x$n_per_group`. It accepts a planning object as
  `n_ind`, takes vectors of `m` / `rho`, and gains `arms`.
* `testdunn()` returns a testflow object (Kruskal-Wallis primary test, Dunn table in `$posthoc$table`) with print,
  plot and `report()`; new `alpha` and `plot` arguments.
* `$primary_test` and each `$alternative_tests` element are basetables, not tibbles.
* Changed defaults:
  * `teststratified()`: `correct = FALSE`, as `testcategorical()`.
  * `testroc()`: `method = "delong"`; the AUC interval is truncated to [0, 1].
  * `testcorrelationmatrix()`: `method = "pearson"`, as `testcorrelation()`; new `p.adjust.method = "BH"`, and the
    headline p and `summary()` decision use the smallest adjusted p.
  * `samplesizesurvival()`: `method = "schoenfeld"` (default) or `"freedman"`; `"exponential"` and `"ph_only"`
    are deprecated aliases. Without `survival_a` only events are computed: `n_total` is `NA` and a message says so.
* `samplesizecontinuous()`: `margin` is the non-inferiority / equivalence margin; passing it as `delta` is
  deprecated.

## New functions

* `samplesizemultinomial()`: sample size for the multinomial goodness-of-fit test (noncentral chi-square), also
  reached by `samplesize(endpoint = "multinomial")`.
* `samplesizekappa()` and `samplesizeicc()` planning functions.

## New arguments

* `testproportion(alternative)`; `testcorrelation(alternative)`; `testcategorical(correct)` (default `FALSE`);
  `testpairedcategorical(exact)` (exact McNemar); `testmultinomial(estimated)` (lowers the df).
* `term` in `testlinearregression()`, `testlogisticregression()`, `testordinalregression()`,
  `testmultinomialregression()`: the F / LR test of the named term(s) is the primary result (omnibus in
  `$alternative_tests$omnibus`); `$alternative_tests$terms` gives one F / LR test per term (J - 1 df for
  multinomial).
* `testcox(term)`: the Wald test of the named term(s) is the primary result; LR test in
  `$alternative_tests$term_lr`, omnibus in `$alternative_tests$omnibus`.
* `testsurvival(rho, alternative)`: Fleming-Harrington weighted log-rank, one-sided test for two groups (printed
  as the signed z); more than two groups are accepted.
* `testdiagnostic(se0, sp0)`: target tests of sensitivity and specificity.
* `testtrend()` accepts the data-first form `testtrend(data, outcome, exposure)`.

## Fixes and output changes

* `testtwogroups()` and `testonesample()` state a one-sided null when `alternative` is one-sided, for every method.
* `testtwogroups(method = "brunnermunzel")` plots group medians with theta and its CI in the subtitle.
* `testonesample(method = "wilcoxon")` returns the Hodges-Lehmann pseudo-median with its CI and a matched-pairs
  rank-biserial effect size.
* `testproportion()` with a survey design uses `survey::degf(design)` df (as `svyciprop()`), is labelled a t
  test, and plots weighted proportions with the design-based CI.
* `testequivalence()` non-inferiority is labelled "One-sided Welch t (non-inferiority)" (or Student t / Wald z),
  not TOST, and its report labels the "95% one-sided" interval.
* `testcategorical()`: for 2 x 2 tables the headline effect size is the risk difference with its Newcombe CI;
  Cramer's V moves to `$alternative_tests$cramers_v` (headline for larger tables). "Recommended test" prints the
  expected-count rule.
* `testpairedcategorical()` states the marginal-homogeneity null; effect sizes are the marginal difference (Wald
  CI) and the discordant odds ratio (exact CI).
* `testrepeatedcategorical()` codes measures on a common level set (fixes a crash with a constant column); null
  worded as exchangeability; `id` deprecated; effect size "Kendall's W from Cochran Q".
* `testmultinomial()` shows the null probabilities in the H0 and report; `p = NULL` no longer warns.
* `testcorrelation()`: effect sizes named "Pearson's r", "Spearman's rho", "Kendall's tau", with magnitudes from
  correlation cut-offs (tau mapped to the r scale); with `covariates`, marginal checks labelled "(marginal)".
* Regression: H0 built from term labels including interactions; with `units`, interaction coefficients are scaled
  by the product of the units; VIFs with interactions come from the main-effects model; McFadden's pseudo R
  squared no longer gets an eta-squared magnitude label; `testordinalregression(potest = "lr")` is a nested LR
  test against the non-proportional cumulative logit.
* `summary()` no longer prints "H0: H0:"; the interval label follows the stored `conf.level` (90% for TOST,
  one-sided for non-inferiority); no "[NA, NA]" line. Welch ANOVA prints both df; `as_tibble()` /
  `as.data.frame()` gain a `df2` column.
* The `$assumptions` table stores every check's p value in `p_value`, and `print()` shows it for every check.
* `report()` gives the CI of the effect estimate when it has one.
* `print()` of `testgroups()` shows the post hoc table.
* `plot()` warns on unused arguments passed through `...`.
* `makecardiodata()` seeds locally and restores the caller's random number stream.
* `sumtab()` stores `p.value` and `SMD` as numbers; printed tables are unchanged.
* `testgroups(posthoc = "welch" / "wilcoxon")`: the table keeps estimate, statistic, per-comparison CI and raw
  `p` next to `p.adj`; the post hoc plot names these per-comparison CIs.
* `testfactorial()`: `type` accepts integer or character values; Type III always uses sum-to-zero contrasts;
  effect size is partial eta squared per term, all terms printed; `$alternative_tests$effect_sizes` gives eta
  squared, partial and generalized eta squared; descriptives by design cell; Type I note corrected.
* `testtrend()`: ordinal result labelled chi-square(1).
* `testrepeated()` / `testrepeatedlong()`: checks and plot use the subjects with every measure, in the order of
  `measures`; numeric `times` give a numeric axis; mixed-ANOVA sums-of-squares type documented. Descriptives
  keep the factor or measure order.
* Kendall's W (Friedman, Cochran Q) and the matched-pairs rank-biserial r use the 0.1 / 0.3 / 0.5 thresholds.
* Every `samplesize*()` object fills both `n_per_group` and `n_total`; survival plans have two equal arms.
* `samplesizecontinuous(design = "paired", objective = "equivalence")`: removed a spurious factor 2; agrees with
  PowerTOST's paired TOST. `design = "repeated"` reports the effective SD of the subject mean and documents the
  estimand.
* `samplesizeprecision(method = "wald")` warns only when n p or n (1 - p) is below 10.
* Power-curve captions for the noncentral chi-square, kappa and ICC plans; the planned n label stays inside the
  plot.
* `testagreement()` unweighted orders categories by factor levels.
* `testdiagnostic()`: the primary statistic is the number correct (printed "number correct = 121"), the interval
  the two-sided accuracy CI, no df.
* `testicc()` reports the average-measure forms ICC(1,k), ICC(2,k), ICC(3,k).
* `testoutliers()` counts distinct flagged rows including Mahalanobis flags, reports rows of the original data,
  uses group-specific fences, and warns only when needed.

# testflow 1.2.1

* Removed the 34 underscore names deprecated in 1.1.1 (`test_two_groups()`, `sample_size()`, `report_test()`, ...).
  Use the glued lowercase names (`testtwogroups()`, `samplesize()`, `reporttest()`, ...); the table under 1.1.1
  lists every pair.

# testflow 1.2.0

* **Changed defaults:** the test is now fixed unless `method = "auto"` is requested. The question decides the test, and the assumption checks describe the data. This completes the change made to `testtwogroups()` in 1.1.15. Results can differ from earlier versions when `method` was not given. Use `method = "auto"` to get the previous behaviour.

  | Function | New default | Old default |
  |---|---|---|
  | `testonesample()`, `testpaired()` | `"t"` | `"auto"` |
  | `testgroups()` | `"welch"` (Welch ANOVA) | `"auto"` |
  | `testrepeated()`, `testrepeatedlong()` | `"anova"` | `"auto"` |
  | `testcorrelation()` | `"pearson"` | `"auto"` |
  | `sumtab()` | `"welch"` | `"auto"` |

* The stored reason of a fixed test reads "Fixed test (method = ...), not chosen from the data". Before, it said "Pre-specified", which the package cannot know.

# testflow 1.1.22

* Bug fix: in `testrepeated()` and `testrepeatedlong()`, the repeated-measures ANOVA and the mixed ANOVA used subjects with missing measures, which gave wrong degrees of freedom and listed terms twice. Every test now uses the subjects with all measures, as the Friedman and post hoc tests already did. The report and the plot say how many subjects that is. Results are unchanged when no measure is missing.
* `testrepeated()` and `testrepeatedlong()` gain `method = c("auto", "anova", "friedman")` to fix the primary test in advance. The default stays `"auto"`.
* With a `between` factor, the report gives the Greenhouse-Geisser p-values of the within-subject terms next to the uncorrected ones, and the plot shows the corrected ones. The numbers were already in `$alternative_tests$mixed_anova`.
* `testmultinomial()` reports Cohen's w as its effect size. Before, it repeated the chi-square statistic.

# testflow 1.1.21

* The `testblandaltman()` report writes the test of the bias as `t(44) = 1.28` instead of `statistic = 1.28`.

# testflow 1.1.20

* `testtwogroups()` gains `method = "brunnermunzel"`, the Brunner-Munzel test of whether one group tends to have larger values (probability of superiority different from 0.5). It does not assume equal spread. The result gives the probability of superiority with its t-based confidence interval and names the reference group. It must be requested: `"auto"` never picks it. Statistic, df, p-value and interval agree with `lawstat::brunner.munzel.test()` to 1e-10. The test is also in `$alternative_tests$brunner_munzel` of every `testtwogroups()` result.

# testflow 1.1.19

* `report()`, `print()`, plot subtitles and rationales write results in APA style: `t(33.10) = 1.50, p = .143` instead of `statistic = 1.50, df = 33.10, p = 0.143`, and `p < .001` instead of `p = <0.001`. Each test has its own symbol (t, F, W, V, S, Q, z, chi-square). Only the text changes: the numbers stored in the result are the same, and tables keep `0.143` and `<0.001`.
* Bug fix: the text of the repeated-measures ANOVA, linear regression and ICC F tests gave one degree of freedom. It now gives both, for example `F(2, 358) = 68.14`. The ICC result gains a `df.error` column.
* Documentation: broken formulas in `?plot.sample_size` stopped the PDF manual from building.

# testflow 1.1.18

* Bug fix: `testtwogroups()`, `testgroups()` and `sumtab()` stopped when every value in one group was the same (for example a rating item answered identically), even with a fixed `method`. The normality check of that group is now "not checked" and the test runs. With `method = "auto"` this leads to the rank test.
* Bug fix: in `testtwogroups()`, `testgroups()`, `testpaired()`, `testonesample()` and `sumtab()`, a test that is undefined because the data do not vary (for example a t test when all paired differences are equal) gives `NA` and the report says so, instead of stopping. The other tests of the result are still computed.
* Bug fix: one-way ANOVA returned a meaningless p-value from rounding error when no group had any variation. It is now `NA`.
* `testcorrelation()` stops with a clear message when a variable is constant.

# testflow 1.1.17

* `sumtab()` gains `method = c("auto", "welch", "student", "wilcoxon")`, the test behind the p-values of the numeric variables. `"auto"` (default, unchanged) picks it per variable from the pre-tests; the others fix one test for the whole table (Welch ANOVA, one-way ANOVA or Kruskal-Wallis with more than two groups). `method = "welch"` gives the same p-values as the `testtwogroups()` default.

# testflow 1.1.16

* New `powerbioequivalence()`: power of the two one-sided tests (TOST) for average bioequivalence at a given total n, for a 2x2 crossover or a parallel design (with `allocation`). `method = "exact"` (default) integrates Owen's Q; `method = "nct"` is the noncentral-t approximation that `samplesizebioequivalence()` uses in its search. Both agree with `PowerTOST::power.TOST()` to 1e-8 over a grid of CV, GMR, n, alpha and limits.
* New `samplesizesequential()`: group sequential design with `k` looks (equal or given information fractions), two- or one-sided, with classical O'Brien-Fleming or Pocock bounds or Lan-DeMets spending (`"ldobf"`, `"ldpocock"`), and an optional non-binding futility bound from Hwang-Shih-DeCani beta spending (`futility = gamma`). Boundaries come from the Armitage-McPherson-Rowe recursive integration, implemented in the package. It returns z boundaries, nominal p-values, cumulative alpha and beta spent, the inflation factor, and, with `n_fixed` (a number or a `samplesize*()` result), the maximum and expected sample sizes under H0 and H1. New `print()` and `plot()` methods. Bounds and inflation factors agree with `gsDesign::gsDesign()` to 1e-6 for K = 2-5; the type I error is checked by simulation.
* `samplesizesequential()` gains `binding = FALSE`. With `binding = TRUE` the HSD futility bound is binding (`gsDesign` `test.type = 3`): the type I error is computed over the continuation region between the futility and efficacy bounds, so the efficacy bounds and the inflation factor are lower, solved jointly with the futility bounds (look by look for spending bounds, through the constant for classical ones). Bounds and inflation factors agree with `gsDesign::gsDesign(test.type = 3)` to about 1e-6 over K = 2-5, both spending functions, alpha 0.025/0.05, beta 0.1/0.2 and gamma -4, -2, 0, 1; the type I error is checked by simulation. `print()` shows "binding" or "non-binding".
* `powerbioequivalence()` and `samplesizesequential()` are described in the README and in the sample-size vignettes.
* `samplesizebioequivalence()` now computes its TOST power through the same internal helper as `powerbioequivalence()`; results are unchanged.

# testflow 1.1.15

* **Changed default:** `testtwogroups()` now runs Welch's t test unless told otherwise (`method = "welch"`). Before, the test was picked from normality and variance pre-tests, which could switch from a comparison of means to a rank test. Use `method = "auto"` to get the previous behaviour.
* `testgroups()` gains `method = c("auto", "anova", "welch", "kruskal")`, and `testpaired()` and `testonesample()` gain `method = c("auto", "t", "wilcoxon")`, to fix the primary test in advance. The default stays `"auto"`.
* Bug fix: the null hypothesis printed for rank tests (Wilcoxon, Kruskal-Wallis, Friedman) said "the population mean or location is equal". It now states the null these tests use: the same distribution in every group, or a distribution symmetric about the reference value. Tests of means now say "mean".

# testflow 1.1.13

* `testgroups()` gains `posthoc = "conover"` (Conover-Iman test on pooled ranks, t with N - k df, any `p.adjust.method`) and `posthoc = "dscf"` (Dwass-Steel-Critchlow-Fligner test, pairwise re-ranking, studentized-range p, Hodges-Lehmann shift as estimate). Both correct for ties. Formulas in `?testgroups`.
* `testrepeated()` and `testrepeatedlong()` gain `posthoc = c("auto", "t", "wilcoxon", "nemenyi", "conover", "none")` and `p.adjust.method = "BH"`. `"auto"` keeps the previous choice (paired t after the ANOVA, paired Wilcoxon after Friedman). `"nemenyi"` and `"conover"` are the all-pairs tests on within-subject ranks after a Friedman test. Formulas in `?testrepeated`.
* New `plot()` methods for `testgroups()` and `testrepeated()` results: `type = "posthoc"` draws one row per pair with the estimate (and simultaneous 95% CI for Tukey and Games-Howell), or the adjusted p-value when the method gives no estimate; pairs below `alpha` in vermillion. `plot(x)` is unchanged.
* Dunn, Conover-Iman, DSCF, Games-Howell, Friedman Nemenyi and Friedman Conover are validated against `PMCMRplus` to 1e-8 (1e-6 for Games-Howell) with ties, unequal group sizes, missing values and several `p.adjust.method` values.
* Bug fix: `testgroups()` stopped with a singleton group (Bartlett and Welch ANOVA need two values per group). The Bartlett check is now "not checked", the Welch ANOVA row is `NA`, and the rank and Tukey post hoc tests run; pairwise Welch t tests stop with a clear message. Unused factor levels of `group` are dropped.

# testflow 1.1.12

* Bug fix (plot): `plot.sample_size(vary = list(hr = ))` on a survival design kept `survival_b` at the planned value, so the patient totals were wrong. Each hazard ratio now sets `survival_b = survival_a^hr` (proportional hazards) and the totals match separate `samplesizesurvival()` calls.
* Bug fix: `samplesizesurvival()` with `survival_a` but no `survival_b` returned the number of events as the sample size; `survival_b` now defaults to `survival_a^hr`. Without `survival_a` the size is still the number of events.
* `plot.sample_size()` gains `what = c("n", "events")` (with `vary`, `"events"` plots total events for survival designs) and `varylabels` (legend text, positional or named by value). The default legend prints the values to 3 significant digits.
* Forest plots: a custom `labels =` entry for a numeric predictor keeps the "(per 10 years)" suffix from `units`/`unitlabels`, unless the label already contains "per ".

# testflow 1.1.11

* Bug fix: `testcox(units = )` now rescales the printed hazard-ratio table and `$alternative_tests$hazard_ratios` (hazard ratio, CI and SE per unit, new `per` column), not only the forest. `$alternative_tests$coefficients` stays on the log scale per raw unit.
* Bug fix: `testcox(crude = TRUE)` stores `$alternative_tests$crude` on the hazard-ratio scale (`estimate`, `conf.low`, `conf.high` are hazard ratios, per `units`), so it matches the plot. Column names are unchanged; `per` is added when `units` is given.
* Bug fix (plot): the `testcox()` forest puts the likelihood-ratio test in the caption, so a plot without title has nothing in the title slot. The text is unchanged; remove it with `caption = NULL`.
* Bug fix (plot): `testmultinomialregression()` panels follow the order of the outcome levels instead of the alphabet.
* Bug fix (plot): under `method = "t"`, the power curve of `plot.sample_size()` is the exact noncentral-t power instead of the scaled normal approximation.
* `testlogisticregression()`, `testordinalregression()`, `testmultinomialregression()` and `testcox()` gain `labels` (named vector: a coefficient name replaces the whole label, a variable name the variable part) and `unitlabels` (unit words, e.g. `c(age = "years")` gives "age (per 10 years)").
* `plot.sample_size()` gains `vary`, a named list with one planning input and its values (e.g. `list(delta = c(2, 3, 4))`, `list(hr = c(0.6, 0.7, 0.8))`): one power curve per value against the total size before dropout, with the size for the planned power marked.
* New `plotclusteradjust()`: cluster-adjusted total size against the ICC, one line per cluster size.
* New `plot()` method for `testcategorical()` results: `type = "residuals"` draws the adjusted standardised residual of each cell (bold beyond +-1.96).
* `testequivalence()` gains `xlab` and `units` for the plot x label.
* `testpaired()` gains `group`: the plot is faceted by group (the tests stay on all pairs).
* `testrepeatedcategorical()` gains `event_label` for the y label and caption.
* `testrepeated()` and `testrepeatedlong()` gain `xlab`, `ylab` and `legendtitle` (`NULL` removes the label).

# testflow 1.1.10

* Bug fix (plots): `plot(x, title = NULL)` (and `subtitle = NULL`, `caption = NULL`) now removes the label; before, `NULL` was ignored.
* Bug fix: `plot()` on a result run with `plot = FALSE` returned `NULL` silently; it now stops with a message saying to rerun with `plot = TRUE`.
* Bug fix (plots): the remaining default plots were redrawn in greys plus the Okabe-Ito blue and vermillion, without "workflow" titles, with real level and term names and the p-value of the primary test in the subtitle. Results are unchanged.
* `testcategorical()`: bars of percent within each group, the event level in blue at the bottom, counts in the segments; for 2 x 2 tables the caption gives RD, RR and OR with CIs. Logical variables show "No"/"Yes".
* `testmultinomial()`: observed bars with the expected counts marked and the standardized residuals printed.
* `testpairedcategorical()`: the paired 2 x 2 table with the discordant cells highlighted, labelled with the real variable and level names.
* `testrepeatedcategorical()`: percent with Wilson CIs per measure; new `event` argument names the plotted level (default the second level, as before). Cochran's Q is unchanged.
* `testtrend()`: percents (or mean scores) with Wilson CIs, the fitted linear trend and the departure-from-linearity p-value.
* `teststratified()`: the forest adds the crude OR row next to the MH pooled OR; zero-margin strata are shown as "not estimable" and strata with a zero cell are flagged.
* `testproportion()`: all observed levels with their names, the success level with its CI, and the subtitle names the primary test (approximate or exact).
* `testequivalence()`: compact plot with the decision interval (90% for TOST) and the 95% CI against the shaded margins.
* `testonesample()`: under the Wilcoxon recommendation the plot shows the median and its order-statistic CI instead of the mean.
* `testtwogroups()` and `testgroups()`: means and CIs are computed on the raw scale, so a log axis added by the user no longer turns them into geometric means.
* `testcorrelation(covariates = )`: the plot shows the residuals of both variables given the covariates, with the partial correlation in the subtitle.
* `testicc()`, `testagreement()`, `testroc()`, `testdiagnostic()`: CIs in place of verbal labels ("good", "excellent"); `testagreement()` highlights the diagonal and angles long level names.
* `testroc()` and `testroccompare()`: the empirical ROC is drawn as a path (ties no longer give a staircase), with Youden points and AUC CIs in the legend.
* `testblandaltman()`: CI bands for the bias and both limits of agreement. `testpaireddiagnostic()`: accent colours and discordant counts in the caption.
* `plot.sample_size()`: power curves for all designs with a power target (normal approximation scaled to the computed size where no exact curve exists), raw bars labelled to one decimal so they match the planned sizes, and no title.
* `testlogisticregression()`, `testordinalregression()`, `testmultinomialregression()` and `testcox()` gain `units` (rescale numeric terms, e.g. `units = c(age = 10)` for the OR per 10 years) and label terms as "variable: level"; `testcox()` gains `crude = FALSE` to add and store univariable HRs.
* `testlinearregression()` gains `view`: with one numeric and one factor predictor it draws the fitted lines by group, otherwise residuals vs fitted.
* `testsurvival()` gains `risktable = TRUE` and `times`: the Kaplan-Meier plot has CI bands and a numbers-at-risk table under the axis.
* `testrepeated()` gains `times` to label the measures on the x axis.

# testflow 1.1.9

* Bug fix (plots): the default plots of `testgroups()`, `testtwogroups()`, `testpaired()`, `testfactorial()`, `testrepeated()`, `testrepeatedlong()` and `testcorrelation()` were redrawn. They use greys plus two colour-blind-safe accents (Okabe-Ito blue and vermillion), drop the "workflow" titles, label both axes, and show the observations with the mean and 95% CI. Results are unchanged.
* Bug fix: the `testpaired()` plot put the second measure first (alphabetical order); it now draws the first (reference) measure, then the second, with one line per subject.
* Bug fix: the `testrepeated()` plot ordered the measures alphabetically and ignored `between`; measures now keep their given order, and with `between` each arm gets its own colour and mean profile with 95% CI. The subtitle gives the mixed ANOVA p-values.
* `testtwogroups()` and `testgroups()` plot captions give the effect size with its 95% CI (when available) instead of the verbal magnitude label ("small").
* `testcorrelation()` plot: the coefficient with its CI and the p-value sit in one subtitle (no caption next to the axis title), and `geom_smooth()` no longer prints its formula message.
* `testfactorial()` plot: dodged means with 95% CI per level of the second factor over jittered observations; the subtitle lists the p-value of each term.
* Plot subtitles print "p < 0.001" instead of "p = <0.001".

# testflow 1.1.8

* Bug fix: `testpaireddiagnostic()` `$primary_test` repeated the sensitivity difference in `effect_size` and `effect_size_name` on the Specificity row; each row now carries its own difference.
* `testcorrelation()` runs the Shapiro-Wilk pre-test only for `method = "auto"`, where it drives the choice; with a given method the normality rows are "not checked" with a note. Results are unchanged.
* Shapiro-Wilk checks no longer warn for n > 5000: they are reported as "not checked" with a note to inspect a Q-Q plot (`shapiro.test()` was already not run).
* Bug fix: `teststratified()` errored in the Breslow-Day step when a stratum had a zero margin (for example no events). Such strata stay in the CMH test and MH odds ratio (as `mantelhaen.test()`) and are left out of Breslow-Day, whose df is the number of informative strata minus one; `breslow_day` and `breslow_day_tarone` gain `strata` and `note`. With fewer than two informative strata Breslow-Day is `NA`. Validated against `DescTools::BreslowDayTest()`.

# testflow 1.1.7

* `testrepeated()` and `testrepeatedlong()`: the repeated-measures ANOVA rows gain `gg.eps`, `hf.eps`, `p.gg` and `p.hf` (Greenhouse-Geisser and Huynh-Feldt epsilon and corrected p-values, as `anova.mlm(test = "Spherical")`), also for the within term and interaction of the mixed ANOVA (`between =`). The epsilons appear in the sphericity check and the report. Validated against `anova.mlm()` and `afex::aov_ez()`.
* `testtwogroups()`: t-test effect sizes now include Hedges' g (exact small-sample factor) as a second row, and both d and g carry noncentral t 95% CIs (`conf.low`, `conf.high`) and a `comparison` column. Validated against `effectsize::hedges_g()` and `effectsize::cohens_d()`.
* `testtwogroups()` (Wilcoxon): the rank-biserial r gets a DeLong 95% CI, through a new second row with the probability of superiority theta = P(X1 > X2) + P(X1 = X2)/2 (r = 2 theta - 1). The report says that W is the Mann-Whitney U of the first factor level. Validated against `pROC::ci.auc(method = "delong")`.
* `testgroups()` gains `posthoc = c("auto", "tukey", "gameshowell", "welch", "wilcoxon", "dunn", "none")` (`TRUE`/`FALSE` still work as `"auto"`/`"none"`) and `p.adjust.method = "BH"`. `"auto"` keeps the previous choice. `$posthoc` gains `table`, a tidy table of the pairwise comparisons. Validated against `TukeyHSD()` and `PMCMRplus::gamesHowellTest()`.
* New `testdunn()`: Dunn's test on ranks pooled over all groups, with tie correction and p adjustment, also available as `testgroups(posthoc = "dunn")`. Validated against `PMCMRplus::kwAllPairsDunnTest()`.
* Bug fix (label): the Kruskal-Wallis effect size labelled "Kruskal epsilon squared" was eta^2_H = (H - k + 1)/(n - k). It is now labelled "Kruskal eta squared (H)" (same value), and a second row gives epsilon^2_H = H/(n - 1), labelled "Kruskal epsilon squared (H)" (validated against `effectsize::rank_epsilon_squared()`).
* `testpaired()`: when the primary test is the Wilcoxon signed-rank test, `$effect_size` adds the matched-pairs rank-biserial correlation r_c after Cohen's dz. Validated against `effectsize::rank_biserial(paired = TRUE)`.
* `print()` shows every effect-size row and its CI when there is one (per-term tables still show the first row).
* New `testbootstrap()`: bootstrap CI (BCa, percentile, basic, normal) for a one-sample statistic or a two-group difference or ratio (`y ~ 1`, `y ~ g`), with stratified resampling; all four intervals in `$alternative_tests$intervals`. Validated against `boot::boot.ci()`.
* New `testpermutation()`: permutation test for two or more groups (mean, median, Welch t, F or a user function), exact when the relabellings are at most 1e5, Monte Carlo otherwise. Validated against `coin::oneway_test()`.
* `testonesample()`: `$alternative_tests$median_ci` gives the distribution-free (binomial order-statistic) CI of the median. Validated against `DescTools::MedianCI(method = "exact")`.
* `testproportion()` gains `exact = c("minlike", "central")` for the exact binomial p-value; `"central"` doubles the smaller tail. Default unchanged.
* `testcategorical()`: 2x2 tables add `$alternative_tests$effect_measures` (risk difference with Newcombe CI, Katz risk ratio, Woolf odds ratio, NNT), with a new `event =` argument. `$posthoc` gives the cell table of adjusted standardised residuals. Validated against `DescTools::BinomDiffCI()` and `OddsRatio()`.
* New `testtrend()`: Cochran-Armitage test for a binary outcome and linear-by-linear test for an ordinal outcome, with the departure-from-trend split. Validated against `prop.trend.test()` and `coin::lbl_test()`.
* New `teststratified()`: Cochran-Mantel-Haenszel test with the Mantel-Haenszel OR (RGB CI), stratum ORs and the Breslow-Day test (with Tarone correction). Validated against `mantelhaen.test()` and `DescTools::BreslowDayTest()`.
* `testcorrelation()` and `testcorrelationmatrix()` gain `covariates =` for partial Pearson or Spearman correlation; the marginal result moves to `$alternative_tests$marginal`. Validated against residual correlation from `lm()`.
* `testroc()` gains `B = 0` and `seed`: with `B > 0`, `$optimal_threshold` adds a percentile bootstrap CI of the Youden threshold. Default unchanged.
* New `testpaireddiagnostic()`: compares the sensitivity and specificity of two tests on the same subjects (McNemar on the discordant pairs, CI of the paired difference). Validated against `mcnemar.test()`.
* New `samplesizecorrelation()`: sample size to detect a correlation (Fisher z). `samplesizecontinuous()` gains `baseline_cor = 0` for an ANCOVA-adjusted parallel design; the `method` argument is now documented (fixes the R CMD check warning).
* `sumtab()` gains `smd = FALSE`: absolute standardised mean differences for two groups. Validated against `tableone::ExtractSmd()`.
* `testcox()`: the assumption table adds one "Proportional hazards (<term>)" row per term from `cox.zph()`, after the global row.
* `testlinearregression()` gains `pretests = TRUE`; `FALSE` skips the residual normality and homoscedasticity tests (reported as "not checked").
* New `testordinalregression()` (proportional-odds model, `MASS::polr()`, with Brant or LR tests of proportional odds) and `testmultinomialregression()` (`nnet::multinom()`, relative-risk ratios). Validated against `polr()`, `brant::brant()` per-term tests and `multinom()`.

# testflow 1.1.6

* New exported `descriptivesnumeric()` and `descriptivescategorical()`: the descriptive tables used inside the workflows, now callable directly.
* `testtwogroups()` gains `method = c("auto", "welch", "student", "wilcoxon")` to pre-specify the primary test instead of choosing it from normality and Levene pre-tests. Default `"auto"` unchanged.
* `testproportion()` gains `weights`, `cluster` and `strata` (column names) for complex survey samples: weighted proportion, design-based t test and logit CI, with the design effect in `$survey`. Validated against `survey::svyttest()` and `survey::svyciprop()`. Default unchanged.
* New `samplesizeprediction()`: minimum sample size for developing a prediction model (Riley et al. 2019, 2020) for binary, survival and continuous outcomes, with the n for each criterion in `$criteria`. Validated against `pmsampsize::pmsampsize()`.
* New `testroccompare()`: paired DeLong test comparing the AUCs of two markers on the same subjects, with the CI of the difference and each AUC's DeLong CI. Validated against `pROC::roc.test()`.
* `testdiagnostic()` gains `ci = c("exact", "wilson")`; `"wilson"` gives Wilson score intervals for sensitivity, specificity, predictive values and accuracy (validated against `binom::binom.confint()`). Default unchanged.
* New `testequivalence()`: TOST equivalence test for two independent groups, for means (Welch or Student t) and proportions (Wald z). An infinite bound gives a non-inferiority test. Validated against one-sided `t.test()` calls and hand formulas. Printed CIs now show their level when it is not 95%.
* New `testblandaltman()`: Bland-Altman bias and limits of agreement with CIs (Bland and Altman 1999 exact-variance SE), normality and proportional-bias checks, and a Bland-Altman plot. Validated against hand computation.
* `testagreement()` gains `weights = c("unweighted", "linear", "quadratic")` for Cohen's weighted kappa on ordered categories, with Fleiss-Cohen-Everitt CI and null SEs. Validated against `irr::kappa2()` and `psych::cohen.kappa()`. Default unchanged.
* `samplesizecontinuous()` gains `method = c("normal", "t")`. `"t"` gives the smallest n whose noncentral-t power reaches the target (as `power.t.test()` and PowerTOST); the default normal approximation is unchanged. Vignettes now refer to `samplesize*()` names.

# testflow 1.1.5

* Welch ANOVA in `testgroups()` now reports its degrees of freedom: `parameter` is the numerator df and `num.df`/`den.df` hold both (was `NA`).

# testflow 1.1.4

* Rank-biserial correlation (`testtwogroups()` Wilcoxon branch) now has the right sign, `r = 2W/(n1 n2) - 1`, agreeing with Cohen's d and `effectsize` (#59).
* `testcategorical()` gains `biascorrect = FALSE`; `TRUE` gives Bergsma's (2013) bias-corrected Cramer's V (#60).
* Welch ANOVA (and one-way ANOVA) results now print and report both df, e.g. `df = 2.00, 28.81` (#61).
* Vignette and assumption labels now say that the two-group variance decision uses Levene's test; the F-test is labelled `F-test (var.test)` (#62).
* `testfactorial()`: `primary_test` has one row per term (main effects and interactions) with F, df, p, eta squared and its own H0; print and report list every term. Levene's test now uses all design cells, not only the first factor (#63).
* `samplesizeprecision()`: the binary one-sample planning note no longer prints unevaluated R code (#64).
* `samplesizebioequivalence()`: the crossover target (`n_adjusted`, `n_total`) is the smallest even total reaching the target exact TOST power (38 for CV 0.25, GMR 0.95, power 0.9, as PowerTOST), rounded to even after dropout. The parallel design also returns `n_total` (#65).
* `testsurvival()`: the hazard ratio is named with its comparison (e.g. `Hazard ratio (F vs M)`) and carries its CI in `$effect_size`; the Cox CI is no longer shown on the log-rank line (#66).
* `testmultinomial()`: docs state it is a goodness-of-fit test of proportions (not multinomial regression) and where results live (#67).
* `testrepeated()` and `testrepeatedlong()`: `between` is now used. It adds a mixed (split-plot) ANOVA as `$alternative_tests$mixed_anova` (#68).
* `testpairedcategorical()` gains `correct = TRUE` for McNemar's continuity correction; the discordant-pair count is fixed (#69).
* Automatic test choices now store a specific `$recommended$rationale` with the Shapiro-Wilk and Levene p-values; `print()` shows it (#70).
* `testcorrelationmatrix()`: the pairwise table (with pairwise `n` and BH `p.adj`) is now also in `$posthoc`, and the docs explain the summary-only primary result.

# testflow 1.1.3

- Fixed a broken Rd link in `sumtab()` docs (`[Q1, Q3]` was parsed as a link).

# testflow 1.1.2

* `samplesizeprecision()`: the help page and vignettes now state explicitly that `width` is the confidence-interval half-width (margin of error), not the full interval length (total length is `2 * width`). Semantics unchanged.
* `testroc()` gains `method = c("hanley", "delong")`. The default stays Hanley-McNeil (now documented as not being DeLong); `method = "delong"` gives the DeLong et al. (1988) nonparametric SE, matching `pROC`. The method used is shown in the primary-test label.

# testflow 1.1.1

* Exported functions were renamed to glued lowercase names (no underscores). The old names still work but are deprecated and will be removed in a future release.

| Old | New |
|---|---|
| `make_cardio_data()` | `makecardiodata()` |
| `report_test()` | `reporttest()` |
| `sample_size()` | `samplesize()` |
| `sample_size_adjust_dropout()` | `samplesizeadjustdropout()` |
| `sample_size_binary()` | `samplesizebinary()` |
| `sample_size_bioequivalence()` | `samplesizebioequivalence()` |
| `sample_size_cluster_adjust()` | `samplesizeclusteradjust()` |
| `sample_size_continuous()` | `samplesizecontinuous()` |
| `sample_size_ordinal()` | `samplesizeordinal()` |
| `sample_size_precision()` | `samplesizeprecision()` |
| `sample_size_survival()` | `samplesizesurvival()` |
| `test_agreement()` | `testagreement()` |
| `test_categorical()` | `testcategorical()` |
| `test_correlation()` | `testcorrelation()` |
| `test_correlation_matrix()` | `testcorrelationmatrix()` |
| `test_cox()` | `testcox()` |
| `test_diagnostic()` | `testdiagnostic()` |
| `test_factorial()` | `testfactorial()` |
| `test_groups()` | `testgroups()` |
| `test_icc()` | `testicc()` |
| `test_linear_regression()` | `testlinearregression()` |
| `test_logistic_regression()` | `testlogisticregression()` |
| `test_multinomial()` | `testmultinomial()` |
| `test_one_sample()` | `testonesample()` |
| `test_outliers()` | `testoutliers()` |
| `test_paired()` | `testpaired()` |
| `test_paired_categorical()` | `testpairedcategorical()` |
| `test_proportion()` | `testproportion()` |
| `test_repeated()` | `testrepeated()` |
| `test_repeated_categorical()` | `testrepeatedcategorical()` |
| `test_repeated_long()` | `testrepeatedlong()` |
| `test_roc()` | `testroc()` |
| `test_survival()` | `testsurvival()` |
| `test_two_groups()` | `testtwogroups()` |

# testflow 1.1.0

* `test_agreement()` now keeps the kappa confidence interval within [-1, 1];
  with small samples the Wald interval could exceed 1.

* testflow no longer depends on 'tibble' or 'tidyselect'. Result tables are
  basetable objects (still data frames), built with 'basetable'.
* New `as.data.frame()` methods for testflow and sample-size results return
  the one-row summary as a plain data frame. `as_tibble()` still works and
  returns the same row as a basetable.
* Column selection arguments (`measures`, `vars`, `factors`) keep accepting
  bare names, strings, `c()`, `a:b` ranges, `-x` exclusions, character
  vectors and `starts_with()`, `ends_with()`, `contains()`, `matches()`,
  `everything()`, `all_of()` and `any_of()`, now resolved without
  'tidyselect'.

# testflow 1.0.5

* `sample_size_precision()` (binary, one sample, `method = "wilson"` or
  `"exact"`): the returned n is now stable. With integer event counts the
  achieved precision is not monotone in n: it could meet the target at the
  returned n and miss it again a few participants later. The search now
  returns the smallest n from which the target holds for every larger n.
* With `method = "wilson"` and `criterion = "expected"`, the interval is now
  evaluated at the anticipated proportion p itself rather than at the rounded
  count `round(n * p)`. The result is monotone in n and can be checked by
  hand with the Wilson formula. Returned n can change slightly (usually
  upward) compared with 1.0.4.
* The reported `achieved_maximum_half_width` now uses exactly the same rule
  as the search.

# testflow 1.0.4

* `test_groups()` and other workflows no longer fail with "Column `median` has
  conflicting types" when an integer outcome has groups of odd and even size
  (`median()` returns an integer for one and a double for the other).
  Numeric descriptives are now always doubles, and internal row-binding
  widens integer/double and all-missing columns before binding; other type
  mismatches still raise an error.
* `test_linear_regression()`, `test_logistic_regression()` and
  `test_factorial()` no longer fail for n > 5000: residual normality is
  reported as "not checked" (Shapiro-Wilk is limited to 3 to 5000
  observations), as already done in `test_groups()`.
* `test_categorical()` no longer fails on large tables where Fisher's exact
  test runs out of workspace: it falls back to a Monte Carlo p-value
  (B = 10000), labelled as such.

# testflow 1.0.3

* `test_two_groups()`, `test_groups()`, `test_correlation()`,
  `test_categorical()`, `test_paired()`, `test_factorial()` and `sumtab()`
  now accept a formula stored in a variable or built with `as.formula()`,
  e.g. `f <- y ~ g; test_two_groups(f, df)`. Previously only a formula
  written inline was recognised.
* `test_linear_regression()` and `test_logistic_regression()` now accept
  factor and character predictors. Descriptives cover the numeric variables
  only, and multicollinearity uses the generalized VIF (GVIF^(1/(2*Df))
  squared) when a term has more than one degree of freedom. A single factor
  predictor no longer triggers a VIF error.
* Long formulas in the regression, survival and factorial workflows are no
  longer split by `deparse()`.

# testflow 1.0.2

* Dropped the `dplyr`, `tidyr`, and `purrr` dependencies entirely, in favor
  of `basetable` and base R:
  - Row-binding (`bind_rows()`) uses `basetable::rbindfill()`; grouped
    counts/means use `basetable::count()`/`aggregate()`.
  - `dplyr::all_of()`/`any_of()`/`everything()` (tidyselect re-exports) now
    go through `tidyselect` directly.
  - `case_when()`-style magnitude classification (`magnitude_cohens_d()`,
    `magnitude_eta2()`, `magnitude_cramers_v()`, `magnitude_auc()`,
    `magnitude_kappa()`, `magnitude_icc()`) uses `cut()`.
  - `purrr::map_dfr()`/`imap_dfr()` are replaced by new internal
    `.map_dfr()`/`.imap_dfr()` helpers built on `basetable::map()`/
    `traverse()`/`rbindfill()`; other purrr verbs (`walk`, `pwalk`, `keep`,
    `map_lgl`, `compact`) use base R or `basetable::compact()`/`map()`
    directly.
  - `tidyr::pivot_longer()`'s simple "melt these columns, keep the rest as
    id columns" pattern is replaced by a new internal
    `.pivot_longer_simple()`; the one `pivot_wider()` call uses
    `stats::reshape()` (converting to a plain data frame first --
    `stats::reshape()` mishandles tibble input).
  - `descriptives_numeric()`'s grouped branch (previously
    `group_by()`/`summarise(across(...))`/`pivot_longer`/`separate`/
    `pivot_wider`) is now a per-group loop reusing the ungrouped
    computation, matching `dplyr::group_by()`'s NA-is-its-own-group
    semantics.
  - `test_outliers()`'s grouped IQR screening (previously
    `group_by()`/`group_modify()`) is now a per-group loop; its
    `left_join()`/per-group `row_number()` use `merge()`/`stats::ave()`.
  All 30+ affected functions cross-checked against their previous dplyr/
  tidyr/purrr implementations on the existing test suite (all pass) plus
  targeted boundary-value comparisons for the `cut()`-based magnitude
  functions. Requires `basetable (>= 1.4.1)` (`compact()`).

# testflow 1.0.1

## Bug fixes

- `sumtab()`, `test_groups()`, `test_two_groups()`, `test_factorial()`,
  `posthoc_groups()`, and the repeated-measures ANOVA helper crashed with
  `str2lang(): unexpected symbol` on column names containing spaces or
  hyphens (e.g. `` `Healthy-lifestyle counselling` ``), because formulas
  were built by pasting raw names into a string. Names are now always
  backtick-quoted before being parsed.
- `sumtab()` on a categorical column with many levels (e.g. ~40 unique
  values against a small group) crashed with `integer overflow in exact
  computation` inside `fisher.test()`. Now falls back to the chi-square
  test of independence with a warning naming the variable, instead of
  erroring.
- `test_paired()`'s Wilcoxon branch never reported a location-shift
  estimate or confidence interval (Hodges-Lehmann pseudomedian), leaving
  `estimate`/`conf.low`/`conf.high` `NA` and inconsistent with the t-test
  branch. `wilcox.test()` is now called with `conf.int = TRUE`.

# testflow 1.0.0

## Bug fixes

- `sumtab()` output no longer gets silently truncated in the console. It
  previously printed as a bare tibble, which hides columns and cuts cell
  text short (e.g. `"58.0 (10.4)…"`) once the table exceeds the console
  width - exactly the columns/values a summary table needs to show in full.
  It now has its own `print.testflow_sumtab()` method (reusing the same
  full-width `data.frame`-based printing already used for other workflow
  result tables), so every column and value is shown.
- Fixed a `NAMESPACE` regression: the file had lost its
  `# Generated by roxygen2: do not edit by hand` header at some point,
  which made `roxygen2::roxygenise()` silently skip regenerating it on every
  subsequent release - so newly exported functions and S3 methods were
  never being registered by the normal `roxygenise()` workflow (the
  `sumtab()` print method above surfaced this: without the header restored,
  `print.testflow_sumtab` never made it into `NAMESPACE`). Header restored;
  `NAMESPACE` now regenerates correctly again.

## Bug fixes (scientific validity)

- `sample_size_bioequivalence(method = "iterative_tost")` now computes the
  two-one-sided-test (TOST) power exactly via the noncentral t distribution
  (Phillips 1990), instead of a normal approximation that treated the
  within-/between-subject variance as known. The previous version
  under-sized bioequivalence studies by up to ~20% at small n or CV/GMR
  combinations away from `GMR = 1` (e.g. 13 vs. the correct 16 subjects for
  a 2x2 crossover at GMR = 0.95, CV = 0.15, 90% power). Verified in package
  tests against `PowerTOST::power.TOST()`, the regulatory-standard,
  Owen's-Q-based implementation, matching exactly for balanced designs.
  **If you sized a bioequivalence study with `testflow` before this fix,
  re-run it** - the corrected `n` may be larger. `method = "normal_approx"`
  is unaffected.

- `test_agreement()`'s hypothesis test of `kappa = 0` now uses the
  null-hypothesis standard error (Fleiss, 1981), instead of incorrectly
  reusing the confidence-interval standard error (Fleiss, Cohen & Everitt,
  1969, evaluated at the observed kappa) as the test denominator. The CI
  itself was already correct and is unchanged. Because the CI-based SE
  understates the correct null SE whenever agreement is materially above
  chance (the typical case), the previous z-statistic was inflated and
  p-values were anti-conservative (too small); in one check this moved z
  from 17.2 to the correct 14.4, matching `irr::kappa2()` exactly. **If you
  relied on a `test_agreement()` p-value near your significance threshold,
  re-run it** - the corrected p-value is larger (less significant).

## Sample-size precision planning

`sample_size_precision(endpoint = "binary", design = "one_sample")` gained
rare-prevalence support (e.g. newborn-screening / rare-event studies):

- New `method = c("wald", "wilson", "exact")`. `"wald"` is unchanged and
  remains the default, so existing calls return identical numbers.
  `"wilson"` and `"exact"` (Clopper-Pearson) instead run a deterministic
  doubling-bisection integer search for the minimum `n` whose confidence
  interval has maximum one-sided half-width no greater than `width` - more
  reliable than the normal approximation for small or extreme proportions.
  The achieved half-width is not perfectly monotone in `n` (integer event
  counts round differently as `n` changes), so the search includes a
  bounded backward repair scan to guard against converging on a
  non-minimal `n`; verified against an exhaustive brute-force scan in the
  package tests.
- New `criterion = c("expected", "worst_case")` controls whether the search
  targets precision at the single anticipated event count, or requires it
  to hold across a prevalence-local band of plausible counts.
- New `min_expected_events` and `max_n` control the rare-event diagnostic
  threshold and the search's upper bound, respectively.
- `x$diagnostics` now reports rare-event planning quantities that a
  CI-width target alone does not guarantee: `expected_events`,
  `probability_zero_events`, `probability_at_least_one_event`,
  `complete_case_n` vs. `adjusted_n` (dropout-inflated), and achieved
  precision at `complete_case_n`. An `approximation_warning` field (and a
  matching single `warning()`) fires when the Wald approximation is used or
  when expected event/non-event counts are small.
- `conservative = TRUE` (worst-case `p = 0.5`) remains `method = "wald"`
  only and now errors informatively if combined with `"wilson"`/`"exact"`,
  since there is no well-defined worst-case `p` for the asymmetric search.
- `print()`, `summary()`, and `as_tibble()` on `sample_size` objects gained
  an optional "Diagnostics" section / columns, populated only when
  diagnostics are available; all previously existing fields are unchanged.

Binary `design = "two_sample"` precision planning (risk-difference
half-width) now implements unequal allocation correctly instead of silently
returning the equal-allocation result whenever `allocation != 1`. This is a
**behavior change** for existing calls with `allocation != 1`; `allocation
= 1` (the default) is numerically unaffected.

A developer-facing numerical validation script
(`inst/validation/validate-sample-size-precision.R`) independently
recomputes achieved confidence intervals and checks the minimum-n property
across a grid of prevalences, widths, and alpha levels.

## Bug fixes

- `test_repeated()`/`test_repeated_long()` no longer error with "missing
  value where TRUE/FALSE needed" on R-devel. `summary()` on an `aovlist`
  fit walks every `Error()` stratum, including the degenerate
  intercept-only stratum (a single fitted value), and a recent change to
  `stats:::summary.aov()`'s perfect-fit check can produce `NA` there. We
  now summarize each stratum independently and skip any that fail,
  since the intercept-only stratum was never used for the reported test.

## Assumption checking

Closed remaining gaps where an assumption was labeled `"not checked"`
because no diagnostic had been implemented (as opposed to being genuinely
uncheckable, e.g. too few observations, which is unchanged). Every
assumption status now reflects either a real check or an honest "not
applicable"/"not enough data" label - never an unimplemented one.

- `car` is now a hard dependency (`Imports`, not `Suggests`): regression
  homoscedasticity (Breusch-Pagan), multicollinearity (VIF), and
  ANOVA/factorial variance homogeneity (Levene's test) no longer fall back
  to `"not checked"` when `car` isn't installed, and `test_factorial(type
  = 2/3)` no longer errors for the same reason.
- Added a real sphericity check for `test_repeated()`/`test_repeated_long()`
  with 3+ conditions, via Mauchly's test (`stats::mauchly.test()` on the
  wide-format multivariate model, `X = ~1`) - verified to match
  `mauchly.test()` and `rstatix::anova_test()` exactly. Reports "not
  applicable" for exactly two conditions, where sphericity isn't defined.
- Added a real symmetry-of-deviations check for `test_one_sample()` and
  `test_paired()` (used to justify the Wilcoxon signed-rank test), via the
  closed-form Cabilio & Masaro (1996) test - verified to match
  `lawstat::symmetry.test(option = "CM", boot = FALSE)` exactly.
- Added a real linearity check for `test_correlation(method = "pearson")`,
  via a quadratic-term F-test (`anova()` comparing `y ~ x` to `y ~ x +
  I(x^2)`) - equivalent to Ramsey's RESET test with a single quadratic
  regressor term, verified to match `lmtest::resettest(power = 2, type =
  "regressor")` exactly.
- `test_correlation_matrix()` now applies a Benjamini-Hochberg correction
  to its pairwise p-values by default (`p.adj` column in the correlation
  table), instead of reporting pairwise p-values with no correction
  applied.

## Sample size planning

- Removed `sample_size_ordinal(method = "whitehead")`. Unlike every other
  formula in the sample-size module, the proportional-odds formula had not
  been checked against a published worked example or an external
  reference implementation (only against itself), and the input
  convention for `probs` (which arm's category distribution to supply) is
  ambiguous across secondary sources describing Whitehead (1993).
  `sample_size_ordinal()` now implements only Noether's method, which was
  independently verified. It no longer takes `method`, `probs`, or
  `odds_ratio` arguments.

# testflow 0.9.0

## Display ergonomics: per-term results tables in console output

Second of two planned display-ergonomics changes (the first added
workflow-specific print titles and field labels). Regression coefficients,
Cox hazard ratios, the diagnostic-accuracy table, the ROC/Youden threshold,
the ICC(1)/(2)/(3) comparison table, correlation-method/pairwise-correlation
tables, factorial ANOVA tables, and every tidy post-hoc result (repeated
measures, repeated categorical, multinomial, paired categorical) were
computed but never shown in `print()`/`summary()` console output - only
reachable via `x$alternative_tests`/`x$posthoc`. They now print directly.

- `R/workflow-display.R`'s registry gained a `table`/`table_label` field
  per applicable workflow, resolved by `workflow_meta()` into a small
  data frame when the referenced field is already tidy (a `data.frame`/
  `tibble`) or a base `table`/`matrix` (auto-converted, with generic
  `Var1`/`Var2`/`Freq` column names relabeled using the same outcome/group
  labels already resolved for that workflow, rather than left meaningless).
- New `tf_table()` helper in `R/print.R` prints these tables, applying the
  same `format_stat()`/`format_p()` conventions already used elsewhere
  (p-value columns get "<0.001" instead of a misleading truncated "0.00";
  integer count columns are formatted without decimal places).
- `groups`/`repeated`'s omnibus-ANOVA post-hoc (`posthoc_groups()`,
  `R/posthoc.R`) wraps a raw `TukeyHSD`/`pairwise.htest` object rather than
  a tidy data frame; it's silently skipped rather than crashing or dumping
  a raw object, matching prior behavior. (`repeated`'s own separate
  paired-comparison post-hoc, from `paired_posthoc_numeric()`, *is* already
  tidy and renders normally - only `groups`' omnibus-ANOVA path is
  affected.) Formatting an arbitrary htest/TukeyHSD object nicely is a
  larger follow-up, not attempted here.
- Fixed a bug caught while verifying wide tables (e.g. the ICC comparison
  table, which combines a long text column with several numeric ones):
  base `data.frame` printing wraps onto a second, visually misaligned block
  of rows once the default 80-character console width is exceeded.
  `tf_table()` now temporarily widens `options(width = ...)` for the
  duration of the print call rather than truncating labels or letting rows
  wrap. The first version of this width calculation didn't account for `NA`
  values (which produce an `NA` width via plain `max()`/`sum()`, in turn
  making `options(width = NA)` error) - caught by the existing assumption-
  structure test suite hitting a real `car::Anova()` aliased-coefficients
  edge case with an all-`NA` ANOVA row, not by a synthetic test written
  after the fact.

Testing: devtools::test() 409/409 passing, including new assertions
pinning table rendering for six representative workflows (regression, Cox,
diagnostic, ICC's no-wrap behavior, agreement's relabeled columns, and the
groups-skips/repeated-renders post-hoc distinction). devtools::check(): 0
errors, 0 warnings, 1 environment-only NOTE, including vignette rebuild
(console-output examples updated automatically).

## Display ergonomics: workflow-specific print titles and field labels

- `print.testflow()` and `print.summary.testflow()` now show a title
  specific to the workflow that actually ran (e.g. "Linear Regression",
  "Cox Proportional Hazards Regression", "Intraclass Correlation") instead
  of the same generic "Statistical test workflow" for every single
  `test_*()` result. The now-redundant separate `Design:` field (which
  always duplicated the same information less legibly) is dropped.
- The `Outcome:`/`Group:` console field labels are now workflow-appropriate
  where `Group:` previously held something other than a comparison group:
  "Predictors" for `test_linear_regression()`/`test_logistic_regression()`/
  `test_cox()`, "Reference" for `test_diagnostic()`, "Rater 1"/"Rater 2" for
  `test_agreement()`, "Time" in place of "Outcome" for the two survival
  workflows, and so on.
- New internal `R/workflow-display.R` centralizes this per-workflow display
  metadata in one registry keyed by `x$workflow`, rather than threading new
  parameters through every `new_testflow()` call site across `R/test_*.R`
  (none of those files changed). `sample_size`-class objects are
  unaffected: their generic "Sample size planning" title already fits every
  call, since they share one purpose unlike the widely varying `test_*()`
  workflows.
- This is the first of two planned display-ergonomics changes; a follow-up
  will surface per-term/per-metric result tables (regression coefficients,
  Cox hazard ratios, the diagnostic-accuracy table, the ROC/Youden
  threshold, the ICC comparison table, and post-hoc results) directly in
  console output, which are currently computed but only reachable via
  `x$alternative_tests`/`x$posthoc`.

## New sample-size functions

- Added `sample_size_bioequivalence()`: two one-sided test (TOST)
  bioequivalence planning on the log scale, for `crossover` or `parallel`
  designs. `method = "iterative_tost"` (default) searches via
  `stats::uniroot()` for the smallest n achieving the exact TOST power,
  verified to recover the documented closed-form special case at GMR=1
  exactly and to match an independently computed `uniroot()` search
  off-center; `method = "normal_approx"` offers the closed-form
  approximation for comparison.
- Added `sample_size_precision()`: sample size for a target confidence-
  interval half-width instead of power against an effect size, covering one-
  and two-sample continuous and binary designs plus log-odds-ratio
  precision.
- Added `sample_size_cluster_adjust()`: design-effect adjustment
  (`DE = 1+(m-1)rho`, plus an unequal-cluster-size approximation) for
  converting an individually randomized sample size to a cluster-randomized
  one. Like `sample_size_adjust_dropout()`, it returns a plain integer, not
  a `sample_size` object.
- `sample_size_ordinal()` gained `method = c("noether", "whitehead")`;
  Whitehead's proportional-odds formula is included with an explicit
  caveat (in both the documentation and the returned assumptions) that,
  unlike every other formula in this release, it has not been validated
  against a published worked example and is sensitive to the anticipated
  category-probability distribution.
- `sample_size_survival()` gained optional `accrual_duration`/`follow_up`
  arguments: when supplied with `survival_a`/`survival_b`, event
  probabilities use a closed-form uniform-accrual adjustment instead of
  assuming every subject is followed for the full study duration. Verified
  to reduce to the existing flat conversion as `accrual_duration -> 0`, and
  to always require more subjects than instantaneous accrual for the same
  event target.
- This is Phase 4 (the last currently planned phase) of the teaching/
  clinical-research expansion that began with regression, survival
  analysis, and diagnostic/agreement statistics. A Bayesian assurance
  function (`ss_assurance` in the original formula spec) remains explicitly
  out of scope: it is simulation-based rather than closed-form and was
  flagged in the spec itself as "a later module, not v1."

## New workflows: diagnostic and agreement statistics

- Added `test_diagnostic()`: sensitivity, specificity, positive/negative
  predictive values, and positive/negative likelihood ratios from a 2x2
  table against a gold-standard reference, each with a confidence interval
  (exact/Clopper-Pearson for the proportions, the closed-form log-scale
  interval of Simel, Samsa & Matchar (1991) for the likelihood ratios). The
  primary test compares overall accuracy to the no-information rate, the
  same convention `caret::confusionMatrix()` uses.
- Added `test_roc()`: AUC computed from the Mann-Whitney U statistic (the
  same identity already used for the package's rank-biserial correlation),
  with the closed-form Hanley & McNeil (1982) confidence interval and the
  Youden's-J-optimal threshold, avoiding a `pROC` dependency.
- Added `test_agreement()`: Cohen's kappa with the Fleiss, Cohen & Everitt
  (1969) large-sample standard error (verified to match
  `psych::cohen.kappa()`'s confidence interval exactly), not the simpler
  approximation that understates variance under uneven category marginals.
- Added `test_icc()`: ICC(1,1), ICC(2,1), and ICC(3,1) via Shrout & Fleiss
  (1979) one-way/two-way ANOVA variance decomposition, with McGraw & Wong
  (1996) F-distribution-based confidence intervals (verified to match
  `irr::icc()` exactly for all three forms). ICC(2,1) (two-way random,
  absolute agreement) is reported as the primary/effect-size estimate,
  following the reliability-study recommendation of Koo & Li (2016).
- None of these four functions needed a new package dependency; every
  formula is implemented directly against a published closed-form reference
  and cross-checked against `psych`/`irr` during development (not shipped
  as dependencies).
- AUC, Cohen's kappa, and ICC get real, citable magnitude conventions
  (Hosmer/Lemeshow/Sturdivant 2013; Landis & Koch 1977; Koo & Li 2016
  respectively) - unlike the hazard ratio and concordance index added in the
  survival-analysis release, where no such convention exists in the
  literature and none was invented.
- Fixed a bug caught while building `test_icc()`: the ICC(2,1) F-test
  (testing whether ICC exceeds 0) was accidentally using the same
  Satterthwaite coefficients as the confidence interval, which are
  evaluated at different points (the null value 0 for the test, the
  estimated ICC for the interval) and must not be shared - this silently
  produced a wildly wrong p-value (0.48 instead of <0.001) for data with
  strong measured reliability.
- Fixed a second, general bug this surfaced: `safe_tidy_htest()` (used by
  most `test_*()` workflows) left stray name attributes on numeric columns
  inherited from the underlying htest object (e.g. `binom.test()$statistic`
  carrying the name `"number of successes"`), which could trip up
  `all.equal()`-based comparisons against independently computed reference
  values despite the numbers being identical.
- This is Phase 3 of a broader expansion (additional sample-size functions
  are planned next).

## New workflows: survival analysis

- Added `test_survival()`: Kaplan-Meier estimation and the log-rank test
  (`survival::survfit()`/`survival::survdiff()`) for a two-group time-to-
  event comparison, with a companion univariate Cox hazard ratio (and its
  confidence interval) as the effect size.
- Added `test_cox()`: Cox proportional hazards regression
  (`survival::coxph()`), with the overall likelihood-ratio test as the
  primary result, per-term hazard ratios, a proportional-hazards assumption
  check via the Schoenfeld residual test (`survival::cox.zph()`), and the
  concordance index as the effect size.
- `survival` is now a hard dependency (`Imports`, not `Suggests`): it ships
  with every standard R installation as a "Recommended" package, so
  `requireNamespace()`-guarding it added complexity without meaningfully
  widening compatibility. `Surv()` is re-exported from `testflow` so it's
  available after `library(testflow)` alone.
- Neither the hazard ratio nor the concordance index is assigned a
  magnitude label (negligible/small/moderate/large): unlike Cohen's d or
  R-squared, there is no widely agreed convention for either, and inventing
  one would overstate how standardized that judgment is. The numeric
  estimate is always reported.
- Fixed a related pre-existing bug this surfaced: `print.testflow()` and
  `make_report()` hid an effect size's estimate entirely whenever its
  magnitude label was `NA`, even when the estimate itself was available.
  Both now show the estimate unconditionally and append the magnitude label
  only when one is assigned.
- This is Phase 2 of a broader expansion (diagnostic/agreement statistics
  and additional sample-size functions are planned next).

## New workflows: regression

- Added `test_linear_regression()`: multiple linear regression via
  `stats::lm()`, with residual normality (Shapiro-Wilk), homoscedasticity
  (Breusch-Pagan), and multicollinearity (variance inflation factor)
  assumption checks, the overall model F-test as the primary result, the
  per-term coefficient table, and R squared / adjusted R squared as the
  effect size.
- Added `test_logistic_regression()`: logistic regression via
  `stats::glm(family = binomial)`, with multicollinearity and influential-
  observation (Cook's distance) assumption checks, the likelihood-ratio test
  against the intercept-only model as the primary result, coefficients on
  both the log-odds and odds-ratio scale, and McFadden's pseudo R squared as
  the effect size.
- Both are documented in `vignettes/statistical-test-workflows.Rmd` and
  `vignettes/effect-size-formulas.Rmd`, and every reported statistic is
  pinned in tests against `summary(lm())`/`summary(glm())` computed
  independently.
- This is Phase 1 of a broader expansion (survival analysis, diagnostic and
  agreement statistics, and additional sample-size functions are planned
  next).

## Statistical test correctness

An exhaustive correctness review of every `test_*()` workflow (run against
base-R references and the package's own documented formulas) found and
fixed the following:

- Fixed `test_two_groups()` reporting Cohen's d (and rank-biserial
  correlation) with the opposite sign from the primary t-test/Wilcoxon test
  it's attached to, whenever group labels weren't already alphabetically
  ordered in the source data. The shared `assert_two_groups()` helper now
  derives group order from `levels(as.factor(...))`, matching what
  `t.test`/`wilcox.test`'s formula interface uses internally, instead of
  first-appearance order in the raw data.
- Fixed `test_repeated()` computing the wrong F-statistic, error degrees of
  freedom, and p-value for the parametric (repeated-measures ANOVA) branch:
  the subject `id` column was never coerced to a factor before
  `aov(y ~ time + Error(id/time))`, so `Error()` built a spurious extra
  stratum instead of the correct `id:time` error term. This affected the
  **default path** (auto-generated subject ids are always integer), and the
  test suite's own reference computation reproduced the same bug rather than
  catching it.
- Fixed `test_categorical()` recommending Fisher's exact test while
  simultaneously showing an "Expected cell counts: acceptable" assumption
  panel for the same table, because the recommendation used an
  any-cell-below-threshold rule while the displayed panel used a different
  (Cochran 80%-of-cells) rule. Both now use the same `fisher_threshold`
  rule, so the panel explains the recommendation actually made.
- Fixed `test_correlation_matrix()` silently doing listwise deletion across
  *all* selected variables before computing pairwise correlations, which
  made `use = "pairwise.complete.obs"` a no-op, discarded usable rows, and
  contradicted its own "Pairwise complete observations are used" assumption
  message. Each pairwise correlation and test now uses its own
  pairwise-complete rows.
- Wired up `test_factorial()`'s `type` parameter, which defaulted to `2` but
  was documented as "a placeholder for future car integration" and always
  computed Type I (sequential) sums of squares regardless of its value. For
  unbalanced factorial designs, Type I vs. Type II vs. Type III sums of
  squares can give substantially different p-values; `type = 2`/`3` now
  dispatch to `car::Anova()` (Type III with the required sum-to-zero
  contrasts), and the reported eta squared is computed from the same sums of
  squares as the reported test rather than always from Type I.
- Fixed `test_multinomial()`'s pairwise post-hoc binomial tests not applying
  a multiple-comparison correction, unlike every other post-hoc helper in
  the package (BH by default). `p.adj`/`p.adjust.method` columns are now
  included.
- Relabeled `posthoc_groups()`'s Welch/Kruskal-Wallis follow-up tests, which
  were called "Games-Howell-style" and "Dunn-style" but are plain
  BH-adjusted pairwise Welch t-tests and pairwise Wilcoxon rank-sum tests
  respectively, not the named procedures (which use a studentized-range or
  pooled-rank-variance correction). Labels now describe what's actually run.
- Fixed `test_one_sample()` and `test_correlation()` labeling unchecked
  assumptions (Wilcoxon symmetry, Pearson linearity) as `"acceptable"` with
  no diagnostic actually performed. Both now use the honest `"warning"`/
  `"not checked"` status already used for the identical situation elsewhere
  in the package (e.g. `test_paired()`'s symmetry check).

## Sample size planning

- Fixed `sample_size_survival()` understating total sample size by a factor
  of 2 whenever `survival_a`/`survival_b` were supplied: the events-to-N
  conversion now correctly applies `N_total = 2 * D_total / (qA + qB)`
  instead of `D_total / (qA + qB)`. This affected superiority,
  non-inferiority, and equivalence planning alike.
- Fixed the sample-size power curve for paired and repeated-measures
  continuous superiority planning, which used a two-sample (parallel-group)
  power formula on a one-sample (paired-difference) result and understated
  plotted power at the target sample size.
- Fixed `sample_size_binary(objective = "equivalence")` silently ignoring
  the `allocation` ratio when `p1 == p2`, which produced incorrect per-group
  sizes for unequal allocation designs.
- Fixed `plot(x, type = "curve")` and `plot(x, type = "both")` erroring for
  every `sample_size` object with curve data: a local tibble column named
  `x` shadowed the `x` (sample-size object) argument during construction.
- Moved sample-size formulas and literature references out of the values
  returned by `sample_size()` and its helpers and into the function
  documentation (`?sample_size_continuous`, etc.), consistent with normal R
  package conventions. `summary()`, `print()`, and `as_tibble()` output no
  longer carries a `formula`/`reference` field.
- Added a "Sample size planning" vignette walking through the supported
  endpoints, designs, and objectives with worked examples.
- Added a "Sample size: complete API reference and formulas" vignette
  covering every `design`/`objective`/`method` combination across
  `sample_size_continuous()`, `sample_size_binary()`,
  `sample_size_survival()`, and `sample_size_ordinal()`, each paired with
  its formula and a runnable example.

## Outlier workflow

- Standardized `test_outliers()` on the same `test_*(formula, data, ...)`
  calling convention used by the other workflow helpers.
- Kept outlier visualization on the generic `plot()` S3 path via
  `plot.testflow()`.
- Hardened assumption printing so workflows with extra diagnostic columns no
  longer break `print()`.

## Output

- Structured printed `testflow` and summary output with `cli`-based colors,
  section headings, field labels, and assumption bullets.
- Interactive console colors are enabled by default for printed `testflow`
  objects and summaries. Set `options(testflow.cli_colors = FALSE)` to disable
  them, or `options(testflow.cli_colors = TRUE)` to force colors in scripts.

## Documentation and release prep

- Added a dedicated `sumtab()` example to the README.
- Added an effect-size formulas vignette documenting the implemented formulas
  for Cohen's d, eta squared, Cramer's V, rank-biserial correlation, Kendall's
  W, and related workflow summaries.
- Added validation tests that pin the documented Cohen's d formulas to the
  implementation.
- Removed generated vignette PDFs from the source repository.

# testflow 0.8.1

## Summary tables

- Added `sumtab()` for formula-driven descriptive summary tables with optional
  automatic p-value selection.

## Validation and documentation

- Added canonical references to workflow documentation and the main vignette.
- Added deeper validation checks against base R/reference calculations for
  one-sample tests, proportions, correlations, categorical association, and
  factorial ANOVA.
- Kept the hardened repeated-measures and post-hoc workflows from `0.8.0`.

# testflow 0.8.0

## Method hardening

- Replaced the repeated-categorical Friedman approximation with an explicit
  Cochran Q implementation for binary repeated measures.
- Added pairwise McNemar post-hoc comparisons for repeated categorical
  workflows.
- Added base R repeated-measures ANOVA extraction for normal repeated numeric
  workflows.
- Added paired post-hoc comparisons for repeated numeric workflows:
  paired t-tests after repeated-measures ANOVA and paired Wilcoxon tests after
  Friedman.
- Added method-specific post-hoc selection for multi-group comparisons:
  Tukey HSD after classical ANOVA, Welch pairwise t-tests after Welch ANOVA,
  and pairwise Wilcoxon tests after Kruskal-Wallis.
- Added validation tests comparing repeated ANOVA and Cochran Q results against
  explicit base R/reference formulas.

# testflow 0.7.0

First public release.

## Workflow API

- Added formula-first support for core study designs:
  - `test_two_groups(outcome ~ group, data = data)`
  - `test_groups(outcome ~ group, data = data)`
  - `test_categorical(x ~ y, data = data)`
  - `test_correlation(y ~ x, data = data)`
  - `test_paired(after ~ before, data = data)`
  - `test_factorial(outcome ~ factor1 * factor2, data = data)`
- Preserved data-first and pipe-friendly calls for existing examples.

## Results

- Primary test results now expose the null hypothesis, confidence interval
  columns when available, and effect size fields.
- `as_tibble()` includes H0, confidence interval, effect size name, effect size
  estimate, effect size magnitude, and decision.

## Documentation

- Added rendered HTML vignettes in `inst/doc`.
- Expanded the README with a list of implemented workflows and tests considered.

## Quality

- Added focused tests for formula-first calls, H0, confidence intervals, and
  effect size exposure.
- Added GitHub Actions R CMD check workflow.
