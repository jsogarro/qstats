# qstats API Reference

Complete public-function index for qstats. **119 functions across 7 namespaces.**

Every function is validated against scipy or statsmodels — see [Numerical Accuracy](../README.md#numerical-accuracy) for per-class tolerances.

For runnable examples, see [`docs/examples.q`](examples.q).

---

## `.special` — Special functions

Source: `src/special.q`

| Function | Signature | Description |
|---|---|---|
| `lgamma` | `[z]` | Log-gamma function `ln Γ(z)` via Lanczos approximation (g=7, n=9) with reflection for z < 0.5 and recurrence for z < 0.1 |
| `betainc` | `[x; a; b]` | Regularized incomplete beta `I_x(a, b)` — dispatches to power series for small parameters (`b·x ≤ 1 ∧ x ≤ 0.5`) and Lentz CF otherwise (Cephes-style) |
| `gammainc` | `[a; x]` | Regularized incomplete gamma `P(a, x)` — series expansion for `x < a + 1`, Lentz continued fraction for `x ≥ a + 1`, and Temme (1979) uniform asymptotic expansion for `a ≥ 1e5` |

---

## `.dist` — Probability distributions

Source: `src/distributions.q`. Every distribution exposes four functions following R's naming convention:

- `d<dist>` — PDF (continuous) or PMF (discrete)
- `p<dist>` — CDF
- `q<dist>` — Quantile (inverse CDF)
- `r<dist>` — Random variates

| Distribution | Functions | Parameters | Reference |
|---|---|---|---|
| Normal | `dnorm`, `pnorm`, `qnorm`, `rnorm` | `[x or p or n; mu; sigma]` | scipy.stats.norm |
| Chi-squared | `dchisq`, `pchisq`, `qchisq`, `rchisq` | `[x or p or n; df]` | scipy.stats.chi2 |
| Student's t | `dt`, `pt`, `qt`, `rt` | `[x or p or n; df]` | scipy.stats.t |
| F | `df`, `pf`, `qf`, `rf` | `[x or p or n; df1; df2]` | scipy.stats.f |
| Uniform | `dunif`, `punif`, `qunif`, `runif` | `[x or p or n; a; b]` | scipy.stats.uniform |
| Beta | `dbeta`, `pbeta`, `qbeta`, `rbeta` | `[x or p or n; alpha; beta]` | scipy.stats.beta |
| Gamma | `dgamma`, `pgamma`, `qgamma`, `rgamma` | `[x or p or n; alpha; beta]` (shape, rate) | scipy.stats.gamma |
| Binomial | `dbinom`, `pbinom`, `qbinom`, `rbinom` | `[k or p or num; n; p]` | scipy.stats.binom |
| Poisson | `dpois`, `ppois`, `qpois`, `rpois` | `[k or p or n; lambda]` | scipy.stats.poisson |
| Exponential | `dexp`, `pexp`, `qexp`, `rexp` | `[x or p or n; rate]` | scipy.stats.expon |

**Algorithm notes:**

- `qchisq` solves in `log(x)` via safeguarded **Halley's method** (3rd-order) with Wilson-Hilferty (`df >= 2`) or small-`x` gamma-series initial guess, bisection fallback, Temme (1979) uniform asymptotic `gammainc` for `a ≥ 1e5`, direct upper-tail `Q` residuals for `p > 0.5`, and a direct Wilson-Hilferty return for `df ≥ 1e12`. Supports all finite scalar `df > 0` (absolute error ≤ 1e-10 vs scipy for `df ∈ [0.1, 20]`, relative error ≤ 1e-9 across tested `df` up to `1e10` and `p ∈ [1e-12, 1 - 1e-12]`, returning `0f` when the true quantile underflows IEEE-754 float64). `qt` uses Halley's method with a Cornish-Fisher initial guess (`df >= 5`). `qf`, `qbeta`, and `qgamma` use safeguarded **Newton-Raphson** with bisection fallback (tie-out tolerance ≤ 1e-6; ≤ 5e-8 on `qt` extreme tails).
- `qnorm` uses Acklam's rational approximation (~1e-7 vs scipy).
- `qbinom`, `qpois` use binary search on the CDF.
- `rnorm` uses Box-Muller; `rgamma` uses Marsaglia-Tsang (2000) with cancellation-free acceptance and direct Wilson-Hilferty expansion for `alpha ≥ 1e15`; `rchisq` fast-paths `df = 1` (squared normals) and `df = 2` (`rexp[n; 0.5]`) and otherwise draws from `rgamma[n; df/2; 0.5]` (supporting any finite `df > 0`, inherited by `rt` and `rf`, with log-space draws for `df < 2` to avoid underflow); `rbinom` is sum-of-Bernoullis; `rpois` is Knuth's multiplicative algorithm.

---

## `.la` — Linear algebra

Source: `src/linalg.q`

| Function | Signature | Description |
|---|---|---|
| `diag` | `[mat]` | Diagonal of a square matrix |
| `diag_matrix` | `[vec]` | Diagonal matrix from a vector |
| `trace` | `[mat]` | Sum of diagonal entries |
| `det` | `[mat]` | Determinant |
| `solve` | `[A; b]` | Solve `A x = b` via `(inv A) mmu b` |
| `crossprod` | `[X]` | `X' X` |
| `outer` | `[x; y]` | Outer product `x · y'` |
| `eye` | `[n]` | n×n identity |
| `is_symmetric` | `[mat; tol]` | Symmetry check within `tol` |
| `cond` | `[mat]` | 2-norm condition number `σ_max / σ_min` of a non-empty square finite numeric matrix (diagonal matrices computed directly; otherwise scale-normalized direct `inv A`, normalized `B = A⁻¹ / max\|A⁻¹\|`, and top eigenvalue of `AᵀA` and `BᵀB` via `.la.eigen_jacobi` for `n ≤ 64` or multi-start power iteration with Jacobi fallback for `n > 64`); returns `0w` on singular/zero matrices; signals `cond: empty matrix`, `cond: mat must be a square matrix`, or `cond: non-finite input` |
| `power_iter` | `[A; maxiter; tol]` | Dominant eigenvalue (largest in magnitude, signed via Rayleigh quotient) of a square finite numeric matrix `A` with a strictly dominant real eigenvalue via multi-start scaled power iteration; returns `0f` on empty `()` or zero matrix and returns the final iterate without signaling on non-convergence; signals `power_iter: A must be a square matrix`, `power_iter: non-finite input`, `power_iter: maxiter must be a positive finite integer`, or `power_iter: tol must be a finite non-negative number` |
| `eigen_jacobi` | `[A]` | Unsorted eigenvalues of a symmetric square finite numeric matrix (diagonal matrices returned directly; otherwise scale-normalized vectorized cyclic Jacobi sweeps with `1e-10 * max\|A\|` symmetry check, `1e-12 * Frobenius(A)` convergence tolerance, max 100 sweeps); returns `` `float$() `` on empty `()`; signals `eigen_jacobi: A must be a symmetric square matrix`, `eigen_jacobi: non-finite input`, `eigen_jacobi: matrix must be symmetric`, or `eigen_jacobi: did not converge` |

---

## `.desc` — Descriptive statistics

Source: `src/descriptive.q`

### Central tendency

| Function | Signature | Description |
|---|---|---|
| `mean` | `[x]` | Arithmetic mean |
| `median` | `[x]` | 50th percentile (type-7) |
| `mode` | `[x]` | Most frequent value(s) |
| `trimmed_mean` | `[x; tr]` | Mean after discarding `tr` fraction from each tail |

### Dispersion

| Function | Signature | Description |
|---|---|---|
| `var` | `[x]` | Sample variance (unbiased, n-1 denominator) |
| `sd` | `[x]` | Sample standard deviation |
| `iqr` | `[x]` | Inter-quartile range (Q3 − Q1) |
| `mad` | `[x]` | Median absolute deviation, scaled to match `scipy ... scale='normal'` |
| `cv` | `[x]` | Coefficient of variation (`sd / |mean|`) |

### Shape

| Function | Signature | Description |
|---|---|---|
| `skewness` | `[x]` | Type-2 sample skewness (R/SAS/SPSS, scipy `bias=False`) |
| `kurtosis` | `[x]` | Type-2 excess kurtosis |

### Order statistics

| Function | Signature | Description |
|---|---|---|
| `quantile` | `[x; p]` | Type-7 quantile (R/numpy default); p may be scalar or vector |
| `percentile` | `[x; p]` | Same as `quantile` but with percentage input |

### Correlation + covariance

| Function | Signature | Description |
|---|---|---|
| `cor` | `[x; y]` | Pearson product-moment correlation |
| `spearman` | `[x; y]` | Spearman rank correlation (average ranks for ties) |
| `kendall` | `[x; y]` | Kendall tau-b rank correlation (O(n²)) |
| `cov` | `[x; y]` | Sample covariance (n−1 denominator) |
| `cov_matrix` | `[X]` | Covariance matrix of a data matrix |
| `cor_matrix` | `[X]` | Pearson correlation matrix |

### Summary tables

| Function | Signature | Description |
|---|---|---|
| `summary` | `[x]` | 8-number summary dictionary `{n, mean, sd, min, q25, median, q75, max}` |
| `freq` | `[x]` | Frequency table `(val, cnt, prop)` |
| `crosstab` | `[x; y]` | Contingency matrix of two categorical vectors |

---

## `.htest` — Hypothesis tests

Source: `src/tests.q`. **All tests return the same 6-key dictionary:**

```q
`statistic`df`p_value`method`alternative`ci ! (stat; df; pval; method_str; alt_str; (lo; hi))
```

Nine tests compute real confidence intervals; the rest return `(0n; 0n)` where a single-parameter CI is not statistically meaningful.

### Parametric

| Function | Signature | Test | CI |
|---|---|---|---|
| `ttest1` | `[x; mu0]` | One-sample t-test | Yes (t-quantile on mean) |
| `ttest2` | `[x; y]` | Two-sample t-test (equal variance, pooled SD) | Yes (mean difference) |
| `welch` | `[x; y]` | Welch's t-test (unequal variance, Satterthwaite df) | Yes (mean difference) |
| `ttest_paired` | `[x; y]` | Paired t-test (reduces to `ttest1` on differences) | Yes (paired mean diff) |
| `ftest` | `[x; y]` | F-test for variance ratio | Yes (F-quantile-inverted) |
| `chisq_gof` | `[observed; expected]` | Chi-squared goodness-of-fit | No (omnibus) |
| `chisq_ind` | `[table]` | Chi-squared test of independence (Yates' correction on 2×2) | No (omnibus) |
| `anova1` | `[y; groups]` | One-way ANOVA F-test | No (omnibus) |
| `cortest` | `[x; y]` | Pearson correlation t-test | Yes (Fisher z transform) |
| `proptest` | `[x; n; p0]` | One-proportion z-test | Yes (Wilson score CI) |

### Nonparametric

| Function | Signature | Test | CI |
|---|---|---|---|
| `ks` | `[x; y]` | Two-sample Kolmogorov-Smirnov (asymptotic Kolmogorov SF) | No (distribution-shape) |
| `mannwhitney` | `[x; y]` | Mann-Whitney U / Wilcoxon rank-sum (tie + continuity correction) | Yes (Hodges-Lehmann, for the shift) |
| `wilcoxon` | `[x; y]` | Wilcoxon signed-rank (paired; tie + continuity correction) | Yes (Hodges-Lehmann, for the pseudomedian of x − y) |
| `hl_shift` | `[x; y]` | Hodges-Lehmann shift estimate: median of all x_i − y_j (R "difference in location"); O(nx·ny) | — |
| `hl_pseudomedian` | `[x; y]` | Hodges-Lehmann pseudomedian: median of the Walsh averages of the non-zero x − y (R "(pseudo)median"); O(n²) | — |
| `shapiro` | `[x]` | Shapiro-Wilk normality (Royston 1992 small-n + large-n branches) | No (omnibus normality) |
| `jarque_bera` | `[x]` | Jarque-Bera normality (biased moments to match scipy) | No (omnibus normality) |

The `mannwhitney` and `wilcoxon` CIs (and those of their `_alt` siblings) equal R's `wilcox.test(exact=FALSE, correct=TRUE, conf.int=TRUE)` up to R's root tolerance `tol.root` (exact at `tol.root=1e-12`): each bound is the pairwise difference (or Walsh average) where R's continuity-corrected normal statistic crosses the critical value. The paired CI drops zero differences, as R does. Where R lowers the confidence level of the paired CI with a "requested conf.level not achievable" warning (small or heavily tied samples), or returns NaN, that bound is `0n`. The two-sample bound is clamped to the extreme difference, as R does. Above 1e7 pairs (nx·ny, or n(n+1)/2 for `wilcoxon`) the CI is not computed and is `(0n; 0n)`.

---

## `.lm` — OLS regression

Source: `src/diagnostics.q`

| Function | Signature | Description |
|---|---|---|
| `fit` | `[X; y]` | Minimal OLS: returns a model dictionary `{X, y, beta, residuals, fitted, leverage, n, p, rss, tss, XtX_inv}` consumed by `.diag.*` |

**Note:** `X` must include the intercept column (typically `(n#1f),'X_raw`). The returned model dict is the expected input to every `.diag.*` function.

---

## `.diag` — Regression diagnostics

Source: `src/diagnostics.q`. All accept a model dict returned by `.lm.fit`.

### Influence

| Function | Signature | Returns |
|---|---|---|
| `vif` | `[model]` | Variance Inflation Factor per non-intercept predictor (R `car::vif` convention) |
| `leverage` | `[model]` | Hat-matrix diagonal (accessor; computed during `.lm.fit`) |
| `cooks_distance` | `[model]` | Cook's distance per observation (internally studentized) |
| `dffits` | `[model]` | Standardized change in fitted value when each observation is deleted (externally studentized) |
| `dfbetas` | `[model]` | n × p matrix of standardized coefficient deltas (matches statsmodels `OLSInfluence.dfbetas`) |

### Autocorrelation

| Function | Signature | Returns |
|---|---|---|
| `durbin_watson` | `[model]` | Standard `.htest` dict — DW statistic in [0, 4] plus p-value P(DW <= observed) (`alternative` = "greater") via a beta approximation with exact null mean and variance, ~1e-3 from R `lmtest::dwtest`; O(n p²) |
| `durbin_watson_alt` | `[model; alt]` | As `durbin_watson` for `` `greater ``; `` `less `` gives 1 − p and `` `two.sided `` gives 2·min(p, 1 − p), as `lmtest::dwtest(alternative=)` |

### Heteroskedasticity

| Function | Signature | Returns |
|---|---|---|
| `breusch_pagan` | `[model]` | Standard `.htest` dict — Koenker's studentized LM = n · R² (matches statsmodels default) |
| `white_test` | `[model]` | Standard `.htest` dict — auxiliary regression includes X, X², and pairwise cross-products of non-constant columns |

### Normality of residuals

| Function | Signature | Returns |
|---|---|---|
| `jarque_bera` | `[model]` | Thin wrapper over `.htest.jarque_bera model``residuals` |

### Model selection

| Function | Signature | Returns |
|---|---|---|
| `rsquared` | `[model]` | Dictionary `{rsq, adj_rsq}` |
| `aic` | `[model]` | Akaike information criterion (full statsmodels formula with normal-error log-likelihood) |
| `bic` | `[model]` | Bayesian information criterion |

### Diagnostic plots

| Function | Signature | Returns |
|---|---|---|
| `residual_data` | `[model]` | Table `(fitted, residuals, std_residuals, leverage, cooks_d)` ready for plotting |

---

## Standard test-result dictionary

Every `.htest.*` and `.diag.*` function that returns a hypothesis-test result uses this 6-key dictionary:

| Key | Type | Notes |
|---|---|---|
| `statistic` | float (or pair for F-based tests) | Test statistic |
| `df` | long, pair, or `0n` | Degrees of freedom (or pair for F/ANOVA, or `0n` when not applicable) |
| `p_value` | float | p-value for the requested alternative |
| `method` | string | Human-readable test name |
| `alternative` | string | `"two.sided"`, `"less"` or `"greater"`, as requested; the plain functions always return `"two.sided"` |
| `ci` | `(lo; hi)` floats, or `(0n; 0n)` | 95% confidence interval where one exists |

This shape is contractual — programmatic consumers can rely on it.

### One-sided alternatives

Ten tests have a sibling named `<name>_alt` with one extra trailing argument `alt`, a symbol: `` `two.sided ``, `` `less `` or `` `greater ``. Any other value (including `` `$"two-sided" `` and the string `"less"`) raises `'invalid_arg: alternative must be one of two.sided, less, greater`. The plain function is the two-sided call of its sibling. Except for `ks_alt`, `greater` means the first sample (or the correlation, proportion or variance ratio) is larger than under the null.

| Function | Signature |
|---|---|
| `ttest1_alt` | `[x; mu0; alt]` |
| `ttest2_alt` | `[x; y; alt]` |
| `welch_alt` | `[x; y; alt]` |
| `ttest_paired_alt` | `[x; y; alt]` |
| `ftest_alt` | `[x; y; alt]` |
| `cortest_alt` | `[x; y; alt]` |
| `proptest_alt` | `[x; n; p0; alt]` |
| `mannwhitney_alt` | `[x; y; alt]` |
| `wilcoxon_alt` | `[x; y; alt]` |
| `ks_alt` | `[x; y; alt]` |

Conventions:

- **One-sided CIs have one finite bound.** The t-tests (`ttest1`, `ttest2`, `welch`, `ttest_paired`) return `(lo; 0w)` for `greater` and `(-0w; hi)` for `less`. `ftest` returns `(lo; 0w)` and `(0f; hi)`. `cortest` returns `(lo; 1f)` and `(-1f; hi)`. `proptest` returns `(lo; 1f)` and `(0f; hi)`. Arithmetic on these bounds sees infinities.
- **`proptest` CI** is the Wilson score interval, no continuity correction, at the one-sided 95% level.
- **`mannwhitney` and `wilcoxon`** return the Hodges-Lehmann CI: `(lo; hi)`, `(lo; 0w)` for `greater` and `(-0w; hi)` for `less`, with `0n` for a bound R cannot give at 95% (see [Nonparametric](#nonparametric)). **`ks`** returns `(0n; 0n)` for every alternative.
- **`ks_alt`** statistic is D⁺ = max(Fx − Fy) for `greater` and D⁻ = max(Fy − Fx) for `less`. The one-sided p-value follows scipy's Hodges approximation, not R's `exp(−2nD²)`. For `ks_alt`, `greater` means the ECDF of x lies above that of y, i.e. x tends to be smaller (R and scipy convention).
- **Not included:** `chisq_gof`, `chisq_ind`, `anova1`, `jarque_bera`, `shapiro`, `breusch_pagan` and `white_test` have no one-sided form. `durbin_watson_alt` is listed under [Autocorrelation](#autocorrelation).
