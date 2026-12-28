# Changelog

All notable changes to qstats are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

The test suite passes all 6287 tests on both kdb+ 4.1 and PeachQ.

### Added

- `.dist` provides CDFs, quantiles and noncentrality estimates for noncentral chi-squared, Student's t and F distributions. Quantile searches use log coordinates and check the smaller tail's relative probability error.
- `.opt.newton` and the `newton` method of `.opt.fit` accept an optional `gtol` (positive finite numeric scalar). When set, the largest absolute gradient component must be at most `gtol` for convergence, even after a tiny step.
- `.dist` provides probability masses, CDFs, quantiles and random draws for negative binomial, geometric and hypergeometric distributions. The limiting Kolmogorov and Studentized range distributions each provide a CDF, an upper-tail probability and a quantile.
- `.special` provides digamma, trigamma, polygamma, expit, logit, log1p, expm1, logsumexp and log binomial coefficients (`lchoose`).
- `.dist` provides densities, CDFs, quantiles and random draws for logistic, Cauchy, lognormal, Weibull, Laplace, inverse Gaussian and Gumbel distributions. The multivariate normal functions `dmvnorm`, `ldmvnorm` and `rmvnorm` evaluate densities and log densities and sample correlated observations.
- `.mle.fit[loglike; x0; opts]` (`src/mle.q`, namespace `.mle`, exported by `init.q` and the single-file bundle): maximum likelihood for any user log-likelihood with `GenericLikelihoodModel` parity. It minimises `-loglike / nobs` through `.opt.fit` (`` `nm ``, `` `powell ``, `` `bfgs ``, `` `lbfgs ``, `` `cg ``, `` `ncg ``, `` `newton ``, `` `basinhopping `` or `` `minimize ``), uses centred numerical score and `approx_hess3` Hessian when none is given, and returns the standard results dictionary plus `hqic`, `aicc`, `hessv`, `cov_type`, `cov_kwds`, `mle_retvals` and `mle_settings` (and `covjac`, `bsejac`, `covjhj`, `bsejhj` when `loglikeobs` is supplied), usable with `.model.summary`, `.model.conf_int`, `.model.t_test` and `.model.wald_test`. `.mle.cov_oim`, `.mle.cov_opg` and `.mle.cov_sandwich` give the observed-information, outer-product and sandwich covariances through the pseudoinverse.
- `.model` provides likelihood and variance information criteria, error IQR, coefficient summaries and confidence intervals, t and Wald tests, table-based design matrices with term metadata, and reusable standardization transforms.
- `init.q`: KDB-X / PeachQ (`>= 0.94`) module entry loaded via ``use`qstats``, loading `src/load.q` quietly without mutating `QSTATS_QUIET` and exporting all ten namespaces (`la`, `special`, `dist`, `desc`, `htest`, `lm`, `diag`, `opt`, `model`, `mle`).
- `QSTATS_QUIET` environment variable support in `src/load.q` to suppress the startup namespace banner when set to any non-empty value other than `0` (also suppressed automatically inside `.m` / `.m.*` module contexts).
- `src/optimize.q` (namespace `.opt`, registered in `src/load.q` and included in the single-file bundle):
  - Numerical differentiation (`statsmodels.tools.numdiff` parity): `.opt.approx_fprime[f; x; opts]`, `.opt.grad[f; x]`, `.opt.approx_hess1[f; x; opts]`, `.opt.approx_hess2[f; x; opts]`, `.opt.approx_hess3[f; x; opts]`, `.opt.hess[f; x]`.
  - 1D root-finding and bounded minimisation (`scipy.optimize` / `statsmodels.tools.rootfinding` parity): `.opt.brent[f; lo; hi; opts]`, `.opt.brentq_expanding[f; opts]`, `.opt.min1[f; lo; hi; opts]`.
  - Core multivariate optimisers (`statsmodels.base.optimizer` parity): `.opt.newton[f; g; h; x0; opts]` (damped Newton-Raphson with Cholesky / `.la.lstsq` fallback and Armijo backtracking), `.opt.bfgs[f; g; x0; opts]` (BFGS with Strong Wolfe / Armijo / approximate-Wolfe line search and inverse Hessian `Hinv`), `.opt.lbfgs[f; g; x0; opts]` (two-loop L-BFGS with optional box `bounds` projection), `.opt.nm[f; x0; opts]` (Nelder-Mead simplex), all supporting optional per-iteration `callback` and non-finite trial-step rejection.
  - `.opt.cg` (Polak-Ribière+), `.opt.ncg` (truncated Newton-CG), `.opt.powell` (direction sets), and `.opt.basinhopping` (Metropolis acceptance with local BFGS or Nelder-Mead).
  - `.opt.fit[f; x0; opts]` dispatches all nine optimiser methods, including `` `minimize `` with `min_method` selection.
- `.special.erf`, `.special.erfc`, `.special.erfinv`, and `.special.erfcinv`: Cody (1969) piecewise rational Chebyshev error functions (sharing one core implementation with `.dist.pnorm`) and Halley / log-`erfcx`-refined inverse error functions; tightened `.special.gammainc_series` and `.special.gammainc_cf` convergence tolerance to `1e-15`.
- `.dist.qnorm` refined via `.special.erfcinv` with strict finite-scalar `mu`/`sigma` and `(0, 1)` `p` validation (matching `scipy.stats.norm.ppf` within `1e-12` relative error across `(0, 1)`, including `p = 0.025` and extreme tails down to `1e-300`, and returning `` `float$() `` on empty input).
- `.la.qr`, `.la.qr_full`, `.la.solve_tri`, `.la.solve_tri_lower`, `.la.chol`, `.la.logdet`, `.la.eigh`, `.la.svd`, `.la.lstsq`, `.la.lstsq_rcond`, `.la.pinv`, and `.la.rank`: scale-normalized thin/full Householder QR, 1-D/2-D triangular solvers, symmetry-validated Cholesky factorization and log-determinant, symmetric eigendecomposition (sharing cyclic Jacobi core with `.la.eigen_jacobi`), QR-preconditioned one-sided Jacobi thin SVD (with `.la.cond` delegating to `.la.svd`), rank-aware minimum-norm least squares (default `max(m, n) * eps` and explicit `rcond` cutoffs), Moore-Penrose pseudoinverse, and numerical matrix rank.
- `.la.logdet_symm`, `.la.matrix_sqrt`, `.la.stationary_solve`, `.la.transf_constraints`, `.la.pinv_ext`, `.la.matrix_rank`, `.la.fullrank`, and `.la.isestimable`: symmetric log-determinant (lower-triangle Cholesky when `check_symm: 0b`, scale-relative symmetry check and symmetrization when `check_symm: 1b`), SVD-based matrix square root / inverse root / nullspace factor, Durbin-Levinson unit-diagonal Toeplitz solver (1-D and 2-D RHS), full-QR linear-constraint null-space basis, extended pseudoinverse returning `` `pinv`sv `` (default `rcond = 1e-15`), matrix rank via column-pivoted QR / SVD / normalized Gram eigenvalues, orthonormal column-space basis (`fullrank`), and scale-invariant linear-contrast estimability check (`isestimable`).

## [1.1.1] — 2026-12-25

### Fixed

- `.diag.white_test` solves the auxiliary regression via column-pivoted Householder QR with column/residual scaling and sets `df = rank(X_aug) - 1`, fixing singular/collinear auxiliary designs (such as 0/1 indicator regressors where `d² = d`), implicit constants, scaled predictors, and wide designs (more auxiliary columns than rows, such as Longley); validates `p ≥ 2`, a constant in `X`, and at least one non-constant predictor, returning `statistic = 0f, p_value = 1f` on constant `e²`.
- `.diag.rsquared` detects explicit and implicit constants in `X`, computes uncentered `R²` (`1 − RSS / ∑y²`) and adjusted `R²` (`1 − (RSS / TSS) · n / (n − p)`) when no constant is present (avoiding `1 − R²` cancellation near `R² = 1`), and returns `0n` when TSS ≤ 0 (including constant `y`), matching statsmodels `OLSResults`.
- `.lm.fit` (plus `.diag.breusch_pagan` and `.diag.dfbetas`) uses column-pivoted Householder QR instead of normal equations `(XᵀX)⁻¹ Xᵀy`, computing `leverage` from `Q`, `XtX_inv` from `R⁻¹`, and `dfbetas` from `U Qᵀ` so ill-conditioned and near-collinear designs match statsmodels OLS. `.lm.fit` validates non-empty rectangular 2-D finite numeric `X`, non-empty 1-D finite numeric `y`, matching row counts, `n > p`, and full column rank (signaling `'invalid_arg` on rank-deficient or non-finite inputs) and stores float-normalized `X` and `y`; `.diag.breusch_pagan` validates `p ≥ 2` and a constant in `X`, scales residuals before squaring, and returns `statistic = 0f, p_value = 1f` on constant `e²`.
- `.dist.pnorm` uses W. J. Cody's (1969) rational Chebyshev `erfc` approximation with split-exponent scaling instead of Abramowitz & Stegun 7.1.26, reducing body error from `~2.3e-7` to `≤ 1e-15`, accurately resolving extreme tails out to `z = -37` (propagating to `.htest.proptest`, `.htest.mannwhitney`, `.htest.wilcoxon`, and their `_alt` siblings), validating finite scalar `mu` and finite positive scalar `sigma`, and mapping integer infinities (`±0W`/`±0Wi`/`±0Wh`) cleanly to `1f`/`0f`.
- `.la.det` replaces `O(n!)` recursive cofactor expansion with row-scaled `O(n³)` LU decomposition with partial pivoting, subnormal-aware log-domain overflow/underflow fallback, and square finite input validation.
- `.dist.dbinom` validates finite non-negative integer scalar `n` and finite scalar `p ∈ [0, 1]`, returns the exact point-mass PMF at `p = 0` (`1` at `k = 0`) and `p = 1` (`1` at `k = n`), returns `0f` outside integer support `{0, …, n}` (negative, `> n`, non-integer, or infinite `k`), propagates `0n`, and removes dead duplicate `lnbinom` lines.
- `.htest.chisq_gof` and `.htest.chisq_ind` validate finite 1-D vectors / rectangular 2-D numeric matrices (rejecting `±0w` and `±0W`/`±0Wi`/`±0Wh`), reject negative observed/cell counts, non-positive expected counts, mismatched `chisq_gof` totals (`> 1e-8` relative tolerance, matching `scipy.stats.chisquare`), and zero row/column totals (signaling `'invalid_arg`), and use transpose-invariant expected-count scaling in `chisq_ind` to prevent 64-bit integer overflow and asymmetric underflow.
- `.desc.trimmed_mean` validates finite scalar `tr ∈ [0, 0.5)` and non-empty numeric `x` (accepting scalars, signaling `'invalid_arg` on empty/invalid inputs to match `statsmodels.stats.robust_compare.trim_mean`), scales retained values to avoid sum overflow, and explicitly propagates `0n` when `x` contains any null.

## [1.1.0] — 2026-12-25

### Added

- One-sided alternatives for ten hypothesis tests. Each has a sibling `<name>_alt` taking a trailing `alt` symbol (`` `two.sided ``, `` `less ``, `` `greater ``): `ttest1_alt`, `ttest2_alt`, `welch_alt`, `ttest_paired_alt`, `ftest_alt`, `cortest_alt`, `proptest_alt`, `mannwhitney_alt`, `wilcoxon_alt`, `ks_alt`. Plain function signatures are unchanged and delegate to `` `two.sided `` (`mannwhitney` and `wilcoxon` also gain the Hodges-Lehmann CI and centre-case p-value changes below).
- One-sided 95% confidence intervals for the t-tests, `ftest`, `cortest` and `proptest`, with an infinite or capped bound on the open side.
- `ks_alt` one-sided p-values follow scipy's Hodges approximation.
- Moment-matching tests (mean and variance, 5 standard errors at N = 100000) for the `.dist` random-variate generators.
- Hodges-Lehmann confidence intervals in the `ci` key of `.htest.mannwhitney`, `.htest.wilcoxon` and their `_alt` siblings, for all three alternatives. On the committed reference cases, finite bounds match R's `wilcox.test(exact=FALSE, correct=TRUE, conf.int=TRUE, tol.root=1e-12)` within `1e-9`. Where R can only give a paired bound at a lower confidence level (or returns NaN), two-sided `wilcoxon` returns `(0n; 0n)` if either endpoint is unavailable, and one-sided `wilcoxon_alt` retains the infinite open bound with `0n` for the unavailable bound; above 1e7 pairs the CI is `(0n; 0n)`.
- `.htest.hl_shift[x;y]` and `.htest.hl_pseudomedian[x;y]`: the Hodges-Lehmann point estimates (median of pairwise differences `x_i − y_j`, and median of Walsh averages of non-zero paired differences `x − y`, verified within `1e-9` on committed R fixtures where R's reference estimate is unique).
- `.diag.durbin_watson_alt[model;alt]`: `less` is 1 − p and `two.sided` is 2·min(p, 1 − p), as `lmtest::dwtest`. `durbin_watson` is the `greater` call.
- `qstats.q`, a single-file build of the library attached to each release, with a SHA-256 checksum. It loads no other file.

### Fixed

- `.htest.mannwhitney` and `.htest.wilcoxon` (two-sided) returned p < 1 when U1 or W+ equals its null mean (e.g. 0.70 for x = 1 4, y = 2 3). They now return 1, as R and scipy do.
- `.dist.rgamma`, `.dist.rbeta` and `.dist.rpois` raised `'type` for any `n ≥ 1`; they now return `n` draws.
- `.dist.rgamma` Marsaglia-Tsang acceptance test had an operator-precedence error that inflated the variance by about 4%.
- `.dist.rpois` underflowed `exp(-λ)` for λ above about 745 (λ = 1000 averaged 746); draws are now generated in log space.
- `.diag.durbin_watson` p-value was wrong (≈1 for most inputs): it used a one-sided difference matrix instead of D'D, and a beta parameter divisor of 2 instead of 4. It now matches `lmtest::dwtest` (exact Pan at n=30: 0.5508 vs the old 0.99984; Monte Carlo 0.5504) to ~1e-3. The `alternative` field is now `"greater"` (the p-value is P(DW <= d)) instead of `"two.sided"`.
- `.diag.durbin_watson` raises `invalid_arg` when n = p + 1, where the null distribution of DW is a point mass and no p-value exists.
- `.diag.durbin_watson` is O(n p²) instead of O(n³): n=1000 takes ~1 ms instead of 23 s, n=2000 ~1 ms instead of 96 s.
- `.la.eigen_jacobi` computes unsorted eigenvalues of a symmetric square finite numeric matrix (diagonal fast path + scale-normalized vectorized cyclic Jacobi sweeps with `1e-10 * max|A|` symmetry check, `1e-12 * ||A||_F` convergence tolerance, and 100-sweep cap), returning `` `float$() `` on empty input and signaling on invalid/non-finite/non-symmetric input or non-convergence.
- `.la.power_iter` validates `maxiter` (positive finite integer) and `tol` (finite non-negative scalar), validates square finite numeric input via shared `.la._check_sq_finite`, and computes the dominant eigenvalue via multi-start scale-normalized power iteration with a signed Rayleigh quotient and eigenpair residual checks so negative eigenvalues keep their sign.
- `.desc.spearman` assigns average ranks to tied values while preserving exact 64-bit integer precision, validates 1-D numeric inputs, propagates nulls, and returns `0n` on empty or single-element inputs; `.htest.mannwhitney`, `.htest.wilcoxon` (including their `_alt` siblings and Hodges-Lehmann `ci = 0n 0n`), `.htest.hl_shift`, and `.htest.hl_pseudomedian` propagate nulls cleanly and avoid integer/Walsh overflow.
- `.dist.rchisq` generates draws via fast paths for `df = 1` / `df = 2` and `.dist.rgamma[n; df/2; 0.5]` for any finite positive scalar `df` (`.dist.rt`, `.dist.rf`, and `.dist.rgamma` validate scalar finite positive parameters and integer finite `n` before range checks, eliminate large-shape cancellation, handle subnormal/near-`DBL_MIN` `df` without `0n`, and return typed `` `float$() `` for `n = 0`).
- `.dist.qchisq` solves in `log(x)` via safeguarded Halley's method with bisection fallback, direct upper-tail `Q` residuals, and direct Wilson-Hilferty return for `df >= 1e12`, backed by `.special._gammainc_pq` with null propagation, shape validation, small-`a` cancellation-free `Q`, Temme (1979) uniform asymptotics for `a >= 1e5`, and a guarded Lentz CF floor (also consumed directly by `.dist.ppois`, `.htest.chisq_gof`, `.htest.chisq_ind`, `.htest.jarque_bera`, `.diag.breusch_pagan`, and `.diag.white_test`).
- `.la.cond` computes diagonal matrices directly and otherwise scale-normalizes non-empty square finite numeric matrices, inverts `A` directly without squaring the condition number, extracts extreme singular values via `.la.eigen_jacobi` (`n <= 64`) or multi-start power iteration with Jacobi fallback (`n > 64`), and returns `0w` for singular matrices.
- `src/load.q` loaded its modules relative to the working directory, so it failed unless q was started in the repository root. It now loads them from its own directory.

## [1.0.0] — 2026-06-09

First stable release. 106 public functions across 7 namespaces, validated against scipy, numpy, and statsmodels by 1162 automated tie-out and unit tests.

### Added

#### `.special` — Special functions (Wave 1)

- `lgamma` via Lanczos approximation (g=7, n=9) with recurrence for `0 < z < 0.1` and reflection when the adjusted argument is `< 0.5`
- `betainc` via Cephes-style dispatch — after symmetry reflection when `x > (a + 1)/(a + b + 2)`, uses power series for small parameters (`b'·x' ≤ 1 ∧ x' ≤ 0.5`) and Lentz continued fraction otherwise
- `gammainc` via series expansion for small x, continued fraction for large x

#### `.dist` — 10 probability distributions × {d, p, q, r} (Waves 1, 2, 7)
- Continuous: normal, chi-squared, Student's t, F, uniform, beta, gamma, exponential
- Discrete: binomial, Poisson
- Quantiles use distribution-specific algorithms: Acklam rational approximation (`qnorm`), Halley's method (`qchisq`, `qt`), safeguarded Newton-Raphson with bisection (`qf`, `qbeta`, `qgamma`), CDF binary search (`qbinom`, `qpois`), and direct inverse formulas (`qunif`, `qexp`)
- Random variates: Box-Muller (normal), Marsaglia-Tsang (gamma), Knuth multiplicative (Poisson), transformation method (others)

#### `.la` — Linear algebra utilities (Wave 1, Wave 6)
- `diag`, `diag_matrix`, `trace`, `det`, `solve`, `crossprod`, `outer`, `eye`, `is_symmetric`
- `cond` — 2-norm condition number via power iteration on `AᵀA`
- `power_iter` — dominant-eigenvalue helper
- `eigen_jacobi` — symmetric-matrix eigenvalue solver (used by Durbin-Watson p-value)

#### `.desc` — Descriptive statistics (Wave 3)
- Central tendency: `mean`, `median`, `mode`, `trimmed_mean`
- Dispersion: `var`, `sd`, `iqr`, `mad` (scaled to scipy `scale='normal'`), `cv`
- Shape: `skewness`, `kurtosis` (both type-2, matching R/SAS/SPSS and scipy `bias=False`)
- Order statistics: `quantile` (type-7, R/numpy default), `percentile`
- Correlation: `cor` (Pearson), `spearman`, `kendall` (tau-b)
- Matrices: `cov`, `cov_matrix`, `cor_matrix`
- Tables: `summary`, `freq`, `crosstab`

#### `.htest` — 15 hypothesis tests (Waves 4, 5) with consistent return shape
- Parametric: `ttest1`, `ttest2` (equal-variance pooled), `welch` (Welch-Satterthwaite df), `ttest_paired`, `ftest` (variance ratio), `chisq_gof`, `chisq_ind` (with Yates correction on 2×2), `anova1`, `cortest`, `proptest`
- Nonparametric: `ks` (2-sample, asymptotic Kolmogorov SF), `mannwhitney` (with tie + continuity correction), `wilcoxon` (paired, with tie + continuity correction), `shapiro` (Royston 1992 small-n and large-n branches), `jarque_bera`
- Real confidence intervals on `ttest1`, `ttest2`, `welch`, `ttest_paired`, `ftest`, `cortest`, `proptest`. Others return `(0n; 0n)` where a single-parameter CI is not statistically meaningful.

#### `.lm` + `.diag` — OLS + regression diagnostics (Wave 6)

- `.lm.fit[X; y]` — minimal OLS returning a model dictionary
- Influence: `vif`, `cooks_distance`, `leverage`, `dfbetas`, `dffits`
- Heteroskedasticity: `breusch_pagan` (Koenker's studentized form, matches statsmodels default), `white_test`
- Autocorrelation: `durbin_watson` (with p-value via an eigenvalue-based beta approximation, corrected in 1.1.0)
- Normality: `jarque_bera` (wrapper over `.htest.jarque_bera` on residuals)
- Model selection: `rsquared` (R² + adjusted), `aic`, `bic` (full statsmodels formula with normal-error log-likelihood)
- Plot support: `residual_data`

### Quality

- **1162 tie-out + unit tests, 0 failures** as of v1.0.0
- Per-function tolerances documented in [README §Numerical Accuracy](README.md#numerical-accuracy)
- Two acknowledged limitations documented at release (Shapiro n=4 W comparison tolerance; Jacobi solver complexity)
- Test framework's `.tst.assert_approx` rejects null/NaN actuals (q's `0n` sorts below every float, so the original assertion silently passed NaN — fixed in Wave 2)

### Notable algorithm choices (post v0 retrospective)

- **Halley's method for tail quantiles** (Wave 8): replaced naive Newton-Raphson on `qchisq`/`qt` extreme tails; extreme-tail tie-out tolerances are `1e-6` for `qchisq` (limited by `df = 1`) and `5e-8` for `qt`.
- **Safeguarded Newton-Raphson** with bisection fallback used on `qf`, `qbeta`, `qgamma` (Wave 2 / Wave 7): naive NR diverges in tails because the PDF collapses.
- **Yates' continuity correction** on `chisq_ind` 2×2 tables (Wave 4): matches R `chisq.test` and scipy `chi2_contingency` defaults.
- **Eigenvalue-based beta approximation** for Durbin-Watson (Wave 8): computed p-value via beta CDF against a matching reference formula at `1e-2` tolerance (superseded in 1.1.0 after fixing the difference matrix and beta scaling).
- **Royston 1992 / Algorithm AS R94** for Shapiro-Wilk (Wave 5 + Wave 8): both n ∈ [12, 5000] log-normal-transform branch and n ∈ [4, 11] γ-transform branch.

### Acknowledged limitations

- `.la.eigen_jacobi` uses iterative Jacobi rotations in pure q, intended for small-to-moderate symmetric matrices.
- `.htest.shapiro` uses a wider `3e-4` W comparison tolerance vs scipy at `n = 4` (`1e-4` for `n ≥ 5`).
- Random variates use q's PRNG (not Mersenne Twister), so seed-matched scipy tie-outs aren't possible; correctness is verified via property-based tests at large n.

[1.1.1]: https://github.com/jsogarro/qstats/compare/c2011b331cd410e7ac242dd4fb528d6348f16b04...v1.1.1
[1.1.0]: https://github.com/jsogarro/qstats/compare/v1.0.0...c2011b331cd410e7ac242dd4fb528d6348f16b04
[1.0.0]: https://github.com/jsogarro/qstats/releases/tag/v1.0.0
