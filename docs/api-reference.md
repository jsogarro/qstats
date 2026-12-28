# qstats API Reference

Complete public-function index for qstats. **251 functions across 10 namespaces.**

Validated via automated tie-out tests against SciPy, NumPy, statsmodels, and R reference values, together with unit and statistical-property tests — see [Numerical Accuracy](../README.md#numerical-accuracy) for per-class tolerances.

For runnable examples, see [`docs/examples.q`](examples.q).

---

## `.special` — Special functions

Source: `src/special.q`

| Function | Signature | Description |
|---|---|---|
| `lgamma` | `[z]` | Log absolute gamma `ln \|Γ(z)\|` (scalar or vector `z ∉ {0, -1, -2, ...}`) via Lanczos approximation (g=7, n=9), with recurrence for `0 < z < 0.1` and reflection when the adjusted argument is `< 0.5` |
| `betainc` | `[x; a; b]` | Regularized incomplete beta `I_x(a, b)` (scalar arguments) — reflects via `1 − I_{1−x}(b, a)` when `x > (a + 1)/(a + b + 2)`, then dispatches to power series when `b'·x' ≤ 1 ∧ x' ≤ 0.5` and Lentz CF otherwise (Cephes-style) |
| `gammainc` | `[a; x]` | Regularized incomplete gamma `P(a, x)` (scalar arguments) — series expansion for `x < a + 1` and Lentz continued fraction for `x ≥ a + 1` (converged to `1e-15`), plus Temme (1979) uniform asymptotic expansion for `a ≥ 1e5` |
| `erf` | `[x]` | Error function `erf(x)` (numeric scalar or 1-D numeric vector) via W. J. Cody's (1969) piecewise rational Chebyshev approximation with split-exponent scaling; maps `±0w` and integer infinities (`±0W`/`±0Wi`/`±0Wh`) to `±1f`, propagates `0n`, and returns `` `float$() `` on empty input |
| `erfc` | `[x]` | Complementary error function `erfc(x) = 1 − erf(x)` (numeric scalar or 1-D numeric vector) sharing the Cody (1969) rational Chebyshev core with `.dist.pnorm`; maps `+0w` and positive integer infinities (`0W`/`0Wi`/`0Wh`) to `0f`, `-0w` and negative integer infinities to `2f`, propagates `0n`, and returns `` `float$() `` on empty input |
| `erfinv` | `[y]` | Inverse error function `erfinv(y)` for `y ∈ [-1, 1]` (numeric scalar or 1-D numeric vector) via Acklam initial guess refined by Halley / log-`erfcx` steps; returns `±0w` at `±1f`, propagates `0n`, returns `` `float$() `` on empty input, and raises `'invalid_arg` on infinities or values outside `[-1, 1]` |
| `erfcinv` | `[y]` | Inverse complementary error function `erfcinv(y)` for `y ∈ [0, 2]` (numeric scalar or 1-D numeric vector) via Acklam initial guess refined by Halley / log-`erfcx` steps (handling positive subnormals without `0.5·y` underflow); returns `0w` at `0f`, `-0w` at `2f`, propagates `0n`, returns `` `float$() `` on empty input, and raises `'invalid_arg` on infinities or values outside `[0, 2]` |
| `digamma` | `[x]` | First derivative of log absolute gamma. Example `.special.digamma 1f` |
| `trigamma` | `[x]` | Second derivative of log absolute gamma. Example `.special.trigamma 1f` |
| `polygamma` | `[n; x]` | Derivative of order `n` of digamma, for integer `n ≥ 0`. Example `.special.polygamma[2;1 2f]` |
| `expit` | `[x]` | Logistic sigmoid, evaluated without exponential overflow. Example `.special.expit -2 0 2f` |
| `logit` | `[p]` | Log odds for `0 ≤ p ≤ 1`, with infinite limits at 0 and 1. Example `.special.logit 0.25 0.5 0.75` |
| `log1p` | `[x]` | `log(1+x)` for `x ≥ -1`, with `-0w` at `-1`. Example `.special.log1p 1e-16` |
| `expm1` | `[x]` | `exp(x)-1`, using a series near zero. Example `.special.expm1 -1e-16` |
| `logsumexp` | `[x]` | Scalar log of the sum of exponentials, shifted by the maximum. Empty input gives `-0w`. Example `.special.logsumexp 900 901f` |
| `lchoose` | `[n; k]` | Log binomial coefficient for integer `n ≥ 0` and integer `0 ≤ k ≤ n`. Example `.special.lchoose[10;2 3]` |

The functions from `digamma` through `lchoose` take a numeric scalar or vector as their last argument and return floats of the same shape, except for the scalar reduction `logsumexp`. Orders and the first argument of `lchoose` are scalars. The gamma derivatives exclude nonpositive integer poles and negative infinity. Invalid shapes, types and domains signal `invalid_arg`.

---

## `.dist` — Probability distributions

Source: `src/distributions.q`. Univariate distributions follow R's naming convention.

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
| Uniform | `dunif`, `punif`, `qunif`, `runif` | `[x or p or n; a; b]` (lower, upper) | scipy.stats.uniform |
| Beta | `dbeta`, `pbeta`, `qbeta`, `rbeta` | `[x or p or n; alpha; beta]` | scipy.stats.beta |
| Gamma | `dgamma`, `pgamma`, `qgamma`, `rgamma` | `[x or p or n; alpha; beta]` (shape, rate) | scipy.stats.gamma |
| Binomial | `dbinom`, `pbinom`, `qbinom`, `rbinom` | `[k or p or num; n; p]` | scipy.stats.binom |
| Poisson | `dpois`, `ppois`, `qpois`, `rpois` | `[k or p or n; lambda]` | scipy.stats.poisson |
| Exponential | `dexp`, `pexp`, `qexp`, `rexp` | `[x or p or n; rate]` | scipy.stats.expon |
| Logistic | `dlogis`, `plogis`, `qlogis`, `rlogis` | `[x or p or n; loc; scale]` | scipy.stats.logistic |
| Cauchy | `dcauchy`, `pcauchy`, `qcauchy`, `rcauchy` | `[x or p or n; loc; scale]` | scipy.stats.cauchy |
| Lognormal | `dlnorm`, `plnorm`, `qlnorm`, `rlnorm` | `[x or p or n; mu; sigma]` | scipy.stats.lognorm |
| Weibull | `dweibull`, `pweibull`, `qweibull`, `rweibull` | `[x or p or n; shape; scale]` | scipy.stats.weibull_min |
| Laplace | `dlaplace`, `plaplace`, `qlaplace`, `rlaplace` | `[x or p or n; loc; scale]` | scipy.stats.laplace |
| Inverse Gaussian | `dinvgauss`, `pinvgauss`, `qinvgauss`, `rinvgauss` | `[x or p or n; mu; lam]` | scipy.stats.invgauss |
| Gumbel (maximum) | `dgumbel`, `pgumbel`, `qgumbel`, `rgumbel` | `[x or p or n; loc; scale]` | scipy.stats.gumbel_r |

For logistic, Cauchy, Laplace and Gumbel, `loc` is the location and `scale` is positive. The lognormal takes the mean and positive standard deviation of the underlying normal. Weibull uses positive shape and scale. Inverse Gaussian takes positive mean `mu` and shape `lam`, equivalent to `scipy.stats.invgauss(mu / lam, scale=lam)`. All parameters are finite scalars.

These seven families return a float for a scalar and a float vector for a vector, including empty input. Quantiles take probabilities strictly between 0 and 1. Random generators return a float vector of length `n` for an integer count `n ≥ 0`. Invalid arguments signal `invalid_arg`.

```q
.dist.dlogis[1 2f;0;1]
.dist.plogis[1 2f;0;1]
.dist.qlogis[0.25 0.75;0;1]
.dist.rlogis[3;0;1]
.dist.dcauchy[1 2f;0;1]
.dist.pcauchy[1 2f;0;1]
.dist.qcauchy[0.25 0.75;0;1]
.dist.rcauchy[3;0;1]
.dist.dlnorm[1 2f;0;1]
.dist.plnorm[1 2f;0;1]
.dist.qlnorm[0.25 0.75;0;1]
.dist.rlnorm[3;0;1]
.dist.dweibull[1 2f;2;3]
.dist.pweibull[1 2f;2;3]
.dist.qweibull[0.25 0.75;2;3]
.dist.rweibull[3;2;3]
.dist.dlaplace[1 2f;0;1]
.dist.plaplace[1 2f;0;1]
.dist.qlaplace[0.25 0.75;0;1]
.dist.rlaplace[3;0;1]
.dist.dinvgauss[1 2f;2;3]
.dist.pinvgauss[1 2f;2;3]
.dist.qinvgauss[0.25 0.75;2;3]
.dist.rinvgauss[3;2;3]
.dist.dgumbel[1 2f;0;1]
.dist.pgumbel[1 2f;0;1]
.dist.qgumbel[0.25 0.75;0;1]
.dist.rgumbel[3;0;1]
```

### Negative binomial, geometric and hypergeometric

| Distribution | Probability mass and CDF | Quantile | Random draws |
|---|---|---|---|
| Negative binomial | `dnbinom[k;n;p]`, `pnbinom[k;n;p]` | `qnbinom[u;n;p]` | `rnbinom[num;n;p]` |
| Geometric | `dgeom[k;p]`, `pgeom[k;p]` | `qgeom[u;p]` | `rgeom[num;p]` |
| Hypergeometric | `dhyper[k;M;n;N]`, `phyper[k;M;n;N]` | `qhyper[u;M;n;N]` | `rhyper[num;M;n;N]` |

The negative binomial counts failures before `n` successes, starting at zero. Its shape `n` can be any positive finite real number. The geometric counts trials through the first success, starting at one. Both take a success probability `0 < p ≤ 1`. The hypergeometric counts successes in `N` draws without replacement from `M` items containing `n` successes. These three parameters are finite integers with `M > 0` and `0 ≤ n,N ≤ M`.

For a numeric scalar or vector `k`, the PMF and CDF return floats of the same shape. The PMF is zero off the integer support. The CDF includes all outcomes up to and including `k`. Quantiles return longs for scalar or vector probabilities `u ∈ [0,1]`. They select the first support point whose CDF reaches `u`, with the lower endpoint at zero probability and `0W` at probability one for unbounded support. Random draws form a long vector of length `num`, a nonnegative int or long. Invalid arguments signal `invalid_arg`.

```q
.dist.dnbinom[0 1 2;2;0.5]
.dist.pnbinom[1;2;0.5]
.dist.qnbinom[0.25 0.5 0.6875;2;0.5]
.dist.rnbinom[3;2;0.5]
.dist.dgeom[1 2 3;0.5]
.dist.pgeom[2;0.5]
.dist.qgeom[0.5 0.75;0.5]
.dist.rgeom[3;0.5]
.dist.dhyper[4 5 6;40;13;18]
.dist.phyper[5;40;13;18]
.dist.qhyper[0.5;40;13;18]
.dist.rhyper[3;40;13;18]
```

### Kolmogorov and Studentized range

| Function | Result |
|---|---|
| `pkolmogorov[x]` | CDF of the limiting two-sided Kolmogorov statistic |
| `skolmogorov[x]` | Upper-tail probability, evaluated directly for large `x` |
| `qkolmogorov[p]` | Lower-tail quantile |
| `ptukey[q;r;v]` | Studentized range CDF at `q` |
| `psturng[q;r;v]` | Upper-tail probability of exceeding `q` |
| `qsturng[p;r;v]` | Studentized range quantile at cumulative probability `p` |

These functions return a float for a numeric scalar and a float vector for a numeric vector. Both quantiles require `0 < p < 1` and use Brent's method. The range takes an integer group count `r ≥ 2` and positive degrees of freedom `v`. Positive infinity (`0w`, `0W`, `0Wi` or `0Wh`) gives the known-scale limit. Invalid inputs signal `invalid_arg`.

The range uses 32-point Gauss–Legendre quadrature over the normal maximum and, for finite `v`, the independent chi scale. The reference is SciPy's `studentized_range`. The statsmodels 0.14.6 `libqsturng` approximation clamps upper tails to [0.001, 0.9]. Here `psturng[3.5;4;20]` returns 0.09495845 (approximately 0.09493009 in `libqsturng`) and `qsturng[0.95;3;3]` returns 5.90959845 (approximately 5.90375797 in `libqsturng`).

```q
.dist.pkolmogorov 0.5 1
.dist.skolmogorov 2
.dist.qkolmogorov 0.95
.dist.ptukey[3.5;4;20]
.dist.psturng[3.5;4;20]
.dist.qsturng[0.95;3;3]
```

### Noncentral chi-squared, t and F

| Distribution | CDF at `x` | Quantile at `p` | Noncentrality for a fixed `x` and `p` |
|---|---|---|---|
| Chi-squared | `pncx2[x;df;nc]` | `qncx2[p;df;nc]` | `ncx2_nc[x;df;p]` |
| Student's t | `pnct[x;df;nc]` | `qnct[p;df;nc]` | `nct_nc[x;df;p]` |
| F | `pncf[x;df1;df2;nc]` | `qncf[p;df1;df2;nc]` | `ncf_nc[x;df1;df2;p]` |

The CDF and quantile functions return a float for a numeric scalar and a float vector for a numeric vector. CDFs accept infinite `x` and propagate nulls. Probabilities satisfy `0 < p < 1`. Degrees of freedom are positive finite scalars. For F, `df1` is the numerator and `df2` the denominator. The noncentrality `nc` is a finite scalar, nonnegative for chi-squared and F and signed for t.

Each `_nc` function takes finite scalar `x` and `p` and returns the float `nc` that gives CDF `p` at `x`. For chi-squared and F, it returns zero when `p` reaches or exceeds the central CDF. Invalid arguments and failed root searches signal `invalid_arg`.

Quantiles and noncentralities use Brent's method on the smaller tail. The quantile search uses log coordinates for chi-squared and F and a signed log transform for t. It checks the relative probability error against `1e-9`. For example, `qncx2[0.25;0.01;1]` returns approximately `1.173761799e-77`.

`nct_nc[200;10;0.5]` returns approximately 193.3070426. SciPy 1.13.1's `nctdtrinc` returns 193.3072732 for the same inputs.

```q
.dist.pncx2[10;5;4]
.dist.qncx2[0.95;5;4]
.dist.ncx2_nc[25;5;0.25]
.dist.pnct[200;10;200]
.dist.qnct[0.95;10;200]
.dist.nct_nc[200;10;0.5]
.dist.pncf[2;3;20;5]
.dist.qncf[0.95;3;20;5]
.dist.ncf_nc[2;3;20;0.25]
```

### Multivariate normal

| Function | Signature | Result |
|---|---|---|
| `dmvnorm` | `[x; mu; sigma]` | Density at each observation |
| `ldmvnorm` | `[x; mu; sigma]` | Log density computed by a triangular solve, including where the density underflows |
| `rmvnorm` | `[n; mu; sigma]` | Matrix of `n` independent draws, one per row, or `()` for zero draws |

`mu` is a finite vector of length `d ≥ 1` and `sigma` is a finite symmetric positive-definite `d × d` covariance matrix. Both density functions return a float for one finite length-`d` vector and a float vector for a nonempty matrix of observations with `d` columns. Invalid dimensions, nonfinite inputs, invalid covariance matrices and counts other than nonnegative integers signal `invalid_arg`.

```q
mu:1 -2f
sigma:(2 0.7;0.7 1)
.dist.dmvnorm[1 -2f;mu;sigma]
.dist.ldmvnorm[(1 -2f;0 0f);mu;sigma]
.dist.rmvnorm[3;mu;sigma]
```

### Univariate algorithms

- `pinvgauss` uses the Chhikara–Folks normal CDF formula with a scaled normal tail. `qinvgauss` applies Brent's method in log space to the smaller tail.

- `qchisq` solves in `log(x)` via safeguarded **Halley's method** (3rd-order) with Wilson-Hilferty (`df >= 2`) or small-`x` gamma-series initial guess, bisection fallback, Temme (1979) uniform asymptotic `gammainc` for `a ≥ 1e5`, direct upper-tail `Q` residuals for `p > 0.5`, and a direct Wilson-Hilferty return for `df ≥ 1e12`. Supports all finite scalar `df > 0` (absolute error ≤ 1e-10 vs scipy for `df ∈ [0.1, 20]`, relative error ≤ 1e-9 across tested `df` up to `1e10` and `p ∈ [1e-12, 1 - 1e-12]`, returning `0f` when the true quantile underflows IEEE-754 float64). `qt` uses Halley's method with normal or Cornish-Fisher initial guesses and a Newton fallback near a zero Halley denominator. `qf`, `qbeta`, and `qgamma` use safeguarded **Newton-Raphson** with bisection fallback (tie-out tolerance ≤ 1e-6; ≤ 5e-8 on `qt` extreme tails).
- `pnorm` shares the Cody (1969) piecewise rational Chebyshev `erfc` core in `.special` with split-exponent scaling (≤ 1e-15 absolute error in `[-4, 4]` and accurate extreme tails out to `z = -37`, matching `scipy.stats.norm.cdf` within `1e-12` relative error); validates finite scalar `mu` and finite positive scalar `sigma` (raising `'invalid_arg` otherwise), maps `±0w` and integer infinities (`±0W`/`±0Wi`/`±0Wh`) to `1f`/`0f`, and propagates `0n`. `dbinom` validates finite non-negative integer scalar `n` and finite scalar `p ∈ [0, 1]` (raising `'invalid_arg` otherwise), returns the exact point-mass PMF at `p = 0` (`1` at `k = 0`) and `p = 1` (`1` at `k = n`), returns `0f` outside integer support `{0, …, n}` (negative, `> n`, non-integer, or infinite `k`), and propagates `0n`.
- `qnorm` computes the normal quantile via `.special.erfcinv` (Acklam initial guess refined by Halley / log-`erfcx` steps, matching `scipy.stats.norm.ppf` within `1e-12` relative error across `(0, 1)` including extreme tails down to `1e-300`); validates numeric scalar or 1-D numeric vector `p` with elements strictly in `(0, 1)`, finite scalar `mu`, and finite positive scalar `sigma` (raising `'invalid_arg` otherwise), and returns `` `float$() `` on empty input.
- `qbinom`, `qpois` use binary search on the CDF.
- `rnorm` uses Box-Muller; `rgamma` uses Marsaglia-Tsang (2000) with cancellation-free acceptance and direct Wilson-Hilferty expansion for `alpha ≥ 1e15`; `rchisq` fast-paths `df = 1` (squared normals) and `df = 2` (`rexp[n; 0.5]`) and otherwise draws from `rgamma[n; df/2; 0.5]` (supporting any finite `df > 0`, inherited by `rt` and `rf`, with log-space draws for `df < 2` to avoid underflow); `rbinom` is sum-of-Bernoullis; `rpois` implements Knuth's algorithm in log space (`O(λ)` per draw).
- The first argument of `d*`, `p*` and `q*` can be a scalar or vector. Quantiles require probabilities strictly between zero and one. `qexp` also accepts zero, and `qunif`, `qbinom`, `qpois`, `qnbinom`, `qgeom` and `qhyper` accept both endpoints. Random generators require a nonnegative integer count. Out-of-range parameters raise `'invalid_arg`.

---

## `.la` — Linear algebra

Source: `src/linalg.q`. Legacy matrix functions (`det`, `cond`, `power_iter`, `eigen_jacobi`) signal `<fn>: ...` error prefixes; newer decompositions and solvers signal `'invalid_arg: ...` on input errors (and `eigh: did not converge` / `svd: did not converge` on non-convergence). Functions taking a trailing `opts` dictionary accept `()!()` (or `` (`$())!() ``) for defaults and signal `'invalid_arg` on non-dictionary inputs (including tables and table-valued dictionaries), non-symbol keys, duplicate keys, unknown keys, or invalid option values.

| Function | Signature | Description |
|---|---|---|
| `diag` | `[mat]` | Diagonal of a square matrix |
| `diag_matrix` | `[vec]` | Diagonal matrix from a vector |
| `trace` | `[mat]` | Sum of diagonal entries |
| `det` | `[mat]` | Determinant of a non-empty square finite numeric matrix via LU decomposition with partial pivoting (`O(n³)`) with log-domain overflow/underflow fallback; signals `det: empty matrix`, `det: mat must be a square matrix`, or `det: non-finite input` |
| `solve` | `[A; b]` | Solve `A x = b` via `(inv A) mmu b` |
| `crossprod` | `[X]` | `X' X` |
| `outer` | `[x; y]` | Outer product `x · y'` |
| `eye` | `[n]` | n×n identity |
| `is_symmetric` | `[mat; tol]` | Symmetry check within `tol` |
| `cond` | `[mat]` | 2-norm condition number `σ_max / σ_min` of a non-empty square finite numeric matrix (monomial — diagonal or row/column-permuted diagonal — matrices computed directly as `max\|v\| / min\|v\|`, returning `0w` if any row or column is zero; otherwise delegates to values-only `.la.svd` and returns `0w` when `σ_min ≤ n · ε · σ_max`); signals `cond: empty matrix`, `cond: mat must be a square matrix`, or `cond: non-finite input` |
| `power_iter` | `[A; maxiter; tol]` | Dominant eigenvalue (largest in magnitude, signed via Rayleigh quotient) of a square finite numeric matrix `A` with a strictly dominant real eigenvalue via multi-start scaled power iteration; returns `0f` on empty `()` or zero matrix and returns the final iterate without signaling on non-convergence; signals `power_iter: A must be a square matrix`, `power_iter: non-finite input`, `power_iter: maxiter must be a positive finite integer`, or `power_iter: tol must be a finite non-negative number` |
| `eigen_jacobi` | `[A]` | Ascending eigenvalues of a symmetric square finite numeric matrix via the shared cyclic Jacobi engine (diagonal matrices returned directly; otherwise pairwise `1e-10` relative symmetry check and local Rutishauser convergence, max 100 sweeps); returns `` `float$() `` on empty `()`; signals `eigen_jacobi: A must be a symmetric square matrix`, `eigen_jacobi: non-finite input`, `eigen_jacobi: matrix must be symmetric`, or `eigen_jacobi: did not converge` |
| `eigh` | `[A]` | Symmetric eigendecomposition via shared cyclic Jacobi engine (pairwise `1e-10` relative symmetry check and local Rutishauser convergence); returns dict `` `values`vectors `` with ascending eigenvalues (`float[]`) and orthonormal eigenvector columns (`n × n`); signals `'invalid_arg` on invalid, non-finite, or non-symmetric input, or `eigh: did not converge` if the sweep limit is reached |
| `qr` | `[A]` | Thin Householder QR decomposition of non-empty finite `m × n` matrix `A` (column-equilibrated to avoid overflow/underflow); returns dict `` `q`r `` with `q` (`m × k`, orthonormal columns) and `r` (`k × n`, upper triangular/trapezoidal) where `k = min(m, n)` |
| `qr_full` | `[A]` | Full Householder QR decomposition of non-empty finite `m × n` matrix `A` (column-equilibrated to avoid overflow/underflow); returns dict `` `q`r `` with `q` (`m × m` orthogonal) and `r` (`m × n` upper trapezoidal) |
| `solve_tri` | `[R; b]` | Solves upper-triangular `R x = b` by row-scaled back-substitution (reads upper triangle of square finite `R`; accepts 1-D vector or 2-D matrix `b`); signals `'invalid_arg` on singular diagonal, dimension mismatch, or non-finite input |
| `solve_tri_lower` | `[L; b]` | Solves lower-triangular `L x = b` by row-scaled forward-substitution (reads lower triangle of square finite `L`; accepts 1-D vector or 2-D matrix `b`); signals `'invalid_arg` on singular diagonal, dimension mismatch, or non-finite input |
| `chol` | `[A]` | Lower-triangular Cholesky factor `L` (`A = L Lᵀ`) of a symmetric positive-definite matrix (diagonally equilibrated with pairwise `1e-10` relative symmetry check); signals `'invalid_arg` if asymmetric or not positive definite |
| `logdet` | `[A]` | Log-determinant `2 · ∑ log diag(chol(A))` of a symmetric positive-definite matrix without determinant overflow/underflow; signals `'invalid_arg` if asymmetric or not positive definite |
| `svd` | `[A]` | Thin singular value decomposition via thin QR and one-sided Jacobi on `R` (transposing first when `m < n`); returns dict `` `u`s`v `` (`u`: `m × k`, `s`: descending length-`k` float vector, `v`: `n × k` with `A = u · diag(s) · vᵀ` and `k = min(m, n)`), completing orthonormal `u` columns cleanly for zero singular values; signals `svd: did not converge` if non-convergent |
| `lstsq` | `[A; b]` | Rank-aware minimum-norm least squares `min ‖A x − b‖₂` via `.la.lstsq_rcond[A; b; 0n]` with default cutoff `max(m, n) · ε · σ_max` (matching `numpy.linalg.lstsq(rcond=None)`); accepts 1-D vector (`length m`) or 2-D matrix (`m × k`) `b` and returns dict `` `x`rank`sv `` (`x`: length-`n` `float[]` or `n × k` `float[][]`, `rank`: `long`, `sv`: descending length-`min(m, n)` `float[]`) |
| `lstsq_rcond` | `[A; b; rcond]` | Rank-aware minimum-norm least squares with explicit relative singular-value cutoff `rcond` (`0n` selects `max(m, n) · ε`; finite `rcond ≥ 0` retains singular values with `σ / σ_max > rcond`); accepts 1-D vector (`length m`) or 2-D matrix (`m × k`) `b` and returns dict `` `x`rank`sv `` (`x`: length-`n` `float[]` or `n × k` `float[][]`, `rank`: effective `long` rank, `sv`: descending length-`min(m, n)` `float[]`) |
| `pinv` | `[A]` | `n × m` Moore-Penrose pseudoinverse via `.la.svd` with cutoff `max(m, n) · ε · σ_max` |
| `rank` | `[A]` | Numerical matrix rank (`long`) via `.la.svd` with cutoff `max(m, n) · ε · σ_max` |
| `logdet_symm` | `[A; opts]` | Log-determinant `2 · ∑ log diag(chol(A))` of a symmetric positive-definite matrix; `opts` accepts `check_symm` (`0b`, default) and `tol` (`1e-10`, default; finite numeric scalar `≥ 0`, `0n` rejected) — when `check_symm` is `0b`, mirrors and Cholesky-factors the lower triangle without checking upper-triangle symmetry (matching `scipy.linalg.cho_factor(..., lower=True)`); when `check_symm` is `1b`, checks exact `A = Aᵀ` directly when `tol = 0` or scale-relative symmetry (`max\|(A / s) − (A / s)ᵀ\| ≤ tol` for `s = max\|A\| > 0`, exact IEEE-754 comparison) before symmetrizing `(0.5 · A) + 0.5 · Aᵀ` whenever `A ≠ Aᵀ` exactly and calling `.la.logdet`; signals `'invalid_arg` on asymmetric (`check_symm: 1b`), non-PD, or invalid options |
| `matrix_sqrt` | `[A; opts]` | Matrix square root (or inverse square root) of a square finite `n × n` matrix via `.la.svd` (`Rᵀ R = A` or `pinv(A)`, and `R` symmetric when `full: 1b`, for symmetric PSD `A`); `opts` accepts `inverse` (`0b`), `full` (`0b`), `nullspace` (`0b`; selects singular values `< threshold` instead of `> threshold` using exact IEEE-754 ordering), and `threshold` (`1e-15`, finite numeric scalar `≥ 0`) — returns `k × n` when `full` is `0b` (`()` when `k = 0`) or `n × n` when `full` is `1b` (`0` matrix when `k = 0`); signals `'invalid_arg` when `nullspace` and `inverse` are both `1b` and any selected singular value is `0f` |
| `stationary_solve` | `[r; b]` | Solves unit-diagonal symmetric Toeplitz linear system `T(r) x = b` via Durbin-Levinson recursion, where `r[0]` is lag 1 (`count r ≥ count[b] - 1`; empty `r` such as `` `float$() `` or `()` is allowed when `count b = 1`, and lags beyond `count[b] - 1` are ignored); accepts non-empty 1-D vector or 2-D matrix `b`, upscales extreme-small columns (`< 1e-290`), runs unscaled otherwise and rescues overflowing columns independently (power-of-2 downscale before full column max), and returns `x` with matching shape; signals `'invalid_arg` on singular leading principal minors, solution overflow, or invalid shapes |
| `transf_constraints` | `[C]` | Orthonormal `p × max(0, p − m)` matrix `T` satisfying `C T = 0` and `Tᵀ T = I` for an `m × p` constraint matrix `C` (spanning the full null space when `rank(C) = m`), taking trailing columns `m..p-1` of ``(.la.qr_full flip C)`q`` (returns `p` empty float rows when `m ≥ p`) |
| `pinv_ext` | `[A; rcond]` | Extended Moore-Penrose pseudoinverse via `.la.svd` returning dict `` `pinv`sv `` (`pinv`: `n × m`, `sv`: descending length-`min(m, n)` singular values); `rcond` accepts strict float `0n` for default `1e-15` (rejecting other null types) or any finite numeric scalar `≥ 0`; signals `'invalid_arg` if reciprocal scaling overflows |
| `matrix_rank` | `[A; opts]` | Numerical matrix rank (`long`); `opts` accepts `method` (`` `qr `` default, `` `svd ``, or `` `ip ``) and `tol` (strict float `0n` default for automatic cutoff, or finite scalar `≥ 0` absolute cutoff) — `` `qr `` uses column-pivoted Householder QR (auto cutoff `\|R[0;0]\| · n · ε`), `` `svd `` uses values-only `.la.svd` (auto cutoff `σ_max · max(m, n) · ε`), and `` `ip `` uses eigenvalues of the unit-normalized nonzero-column Gram matrix (auto cutoff `λ_max · n_nz · ε`, explicit `tol` applies to normalized Gram eigenvalues; returns `0` on all-zero matrices) |
| `fullrank` | `[A; opts]` | Orthonormal `m × r` basis from the top `r` left singular vectors of `.la.svd` (spanning `col(A)` when `r = rank(A)`); `opts` accepts `r` (strict `-7h` `0N` default for automatic numerical rank, or finite integer scalar of type `-5..-7h` with `0 ≤ r ≤ min(m, n)`); returns `m` empty float rows only when effective rank `r = 0` (explicit `r = 0`, or default `0N` with numerical rank `0`) |
| `isestimable` | `[C; D]` | Tests whether linear contrast `C` (1-D length-`p` vector or `q × p` 2-D matrix) is estimable on `n × p` design matrix `D` (`rowspace(C) ⊆ rowspace(D)`) via a single thin `.la.svd` of `D` and row-space orthogonal projection (normalizing each nonzero contrast row for scale invariance, with direction-aware backward-error tolerance `max(n, p) · ε · max(1, ‖(Vᵣᵀ u) · (σ₀ / σᵣ)‖₂)`, and returning `0f = max\|C\|` when `D` is all zeros) |

---

## `.desc` — Descriptive statistics

Source: `src/descriptive.q`

### Central tendency

| Function | Signature | Description |
|---|---|---|
| `mean` | `[x]` | Arithmetic mean |
| `median` | `[x]` | 50th percentile (type-7) |
| `mode` | `[x]` | Most frequent value(s) |
| `trimmed_mean` | `[x; tr]` | Mean after discarding `tr` fraction from each tail; requires finite scalar `tr ∈ [0, 0.5)` and non-empty numeric `x` (accepts scalars; raises `'invalid_arg` on empty/invalid inputs, matching `statsmodels.stats.robust_compare.trim_mean` on empty input), and explicitly propagates `0n` if `x` contains any null |

### Dispersion

| Function | Signature | Description |
|---|---|---|
| `var` | `[x]` | Sample variance (unbiased, n-1 denominator) |
| `sd` | `[x]` | Sample standard deviation |
| `iqr` | `[x]` | Inter-quartile range (Q3 − Q1) |
| `mad` | `[x]` | Median absolute deviation, scaled to match `scipy ... scale='normal'` |
| `cv` | `[x]` | Coefficient of variation (`sd / \|mean\|`) |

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
| `cov_matrix` | `[X]` | `p × p` covariance matrix of an `n × p` data matrix (observations in rows) |
| `cor_matrix` | `[X]` | `p × p` Pearson correlation matrix of an `n × p` data matrix (observations in rows) |

### Summary tables

| Function | Signature | Description |
|---|---|---|
| `summary` | `[x]` | 8-number summary dictionary `{n, mean, sd, min, q25, median, q75, max}` |
| `freq` | `[x]` | Frequency table `(val, cnt, prop)` |
| `crosstab` | `[x; y]` | Unlabeled contingency matrix of two categorical vectors (rows sorted by `asc distinct x`, columns by `asc distinct y`) |

---

## `.htest` — Hypothesis tests

Source: `src/tests.q`. **All hypothesis-test functions return the same 6-key dictionary** (`.htest.hl_shift` and `.htest.hl_pseudomedian` return scalar estimates):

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
| `chisq_gof` | `[observed; expected]` | Chi-squared goodness-of-fit; requires equal-length 1-D finite numeric vectors (`count observed = count expected`, `k ≥ 2`), finite non-negative `observed`, finite strictly positive `expected`, and `sum observed` agreeing with `sum expected` within `1e-8` relative tolerance (matching `scipy.stats.chisquare`; raises `'invalid_arg` otherwise) | No (omnibus) |
| `chisq_ind` | `[tbl]` | Chi-squared test of independence on a rectangular `r × c` finite numeric contingency matrix (`r ≥ 2, c ≥ 2`; list of row vectors, e.g. from `.desc.crosstab`; Yates' correction on 2×2); requires finite non-negative entries, strictly positive row and column totals, and finite grand total (raises `'invalid_arg` otherwise) | No (omnibus) |
| `anova1` | `[y; groups]` | One-way ANOVA F-test | No (omnibus) |
| `cortest` | `[x; y]` | Pearson correlation t-test | Yes (Fisher z transform) |
| `proptest` | `[x; n; p0]` | One-proportion z-test | Yes (Wilson score CI) |

### Nonparametric

| Function | Signature | Test | CI |
|---|---|---|---|
| `ks` | `[x; y]` | Two-sample Kolmogorov-Smirnov (asymptotic Kolmogorov SF) | No (distribution-shape) |
| `mannwhitney` | `[x; y]` | Mann-Whitney U / Wilcoxon rank-sum (returns `U1` for `x`; tie + continuity correction) | Yes (Hodges-Lehmann, for the shift) |
| `wilcoxon` | `[x; y]` | Wilcoxon signed-rank (paired; drops zero differences, returns `W+` for all alternatives; tie + continuity correction) | Yes (Hodges-Lehmann, for the pseudomedian of x − y) |
| `hl_shift` | `[x; y]` | Hodges-Lehmann shift estimate: median of all x_i − y_j (R "difference in location"); O(nx·ny) | — |
| `hl_pseudomedian` | `[x; y]` | Hodges-Lehmann pseudomedian: median of the Walsh averages of the non-zero x − y (R "(pseudo)median"); O(n²) | — |
| `shapiro` | `[x]` | Shapiro-Wilk normality (Royston 1992 small-n + large-n branches; requires `4 ≤ n ≤ 5000`, raises `'invalid_arg` otherwise) | No (omnibus normality) |
| `jarque_bera` | `[x]` | Jarque-Bera normality (biased moments to match scipy) | No (omnibus normality) |

On the committed reference cases, finite `mannwhitney` and `wilcoxon` CIs (and those of their `_alt` siblings) match R's `wilcox.test(exact=FALSE, correct=TRUE, conf.int=TRUE, tol.root=1e-12)` within `1e-9`: each bound is the pairwise difference (or Walsh average) where R's continuity-corrected normal statistic crosses the critical value. The paired test and CI drop zero differences, as R does; `wilcoxon`, `wilcoxon_alt`, and `hl_pseudomedian` require equal-length inputs with at least one non-zero difference (otherwise raising `'invalid_arg: all paired differences are zero`). Where R lowers the confidence level of the paired CI with a "requested conf.level not achievable" warning (small or heavily tied samples), or returns NaN, a two-sided `wilcoxon` interval returns `(0n; 0n)` if either endpoint check fails, while a one-sided interval retains the infinite open bound and sets the unavailable bound to `0n` (`(0n; 0w)` or `(-0w; 0n)`). The two-sample bound is clamped to the extreme difference, as R does. Above 1e7 pairs (`nx·ny`, or `n_nz(n_nz+1)/2` for `wilcoxon` where `n_nz` is the count of non-zero paired differences) the CI is not computed and is `(0n; 0n)` for every alternative, including one-sided alternatives.

---

## `.lm` — OLS regression

Source: `src/diagnostics.q`

| Function | Signature | Description |
|---|---|---|
| `fit` | `[X; y]` | Minimal OLS via column-pivoted Householder QR (validates non-empty rectangular 2-D finite numeric `X` with `p ≥ 1`, non-empty 1-D finite numeric `y`, matching row counts, `n > p`, and full column rank, raising `'invalid_arg` otherwise; computes `leverage` from `Q` and `XtX_inv` from `R⁻¹` without forming `XᵀX`; stores float-normalized `X` and `y` and sets `tss = 0f` when `y` is constant): returns a model dictionary `{X, y, beta, residuals, fitted, leverage, n, p, rss, tss, XtX_inv}` consumed by `.diag.*` |

**Note:** `.lm.fit` does not add or validate an intercept column. `.diag.rsquared`, `.diag.breusch_pagan`, and `.diag.white_test` detect explicit or implicit constants automatically (`rsquared` falls back to uncentered `R²` when none is present; `breusch_pagan` and `white_test` require `p ≥ 2` and a constant in `X`). Supply an intercept as column 0 (typically `(n#1f),'X_raw`) for `vif`, which always skips column 0.

---

## `.diag` — Regression diagnostics

Source: `src/diagnostics.q`. All accept a model dict returned by `.lm.fit`.

### Influence

| Function | Signature | Returns |
|---|---|---|
| `vif` | `[model]` | Variance Inflation Factor for columns `1..p-1`, unconditionally skipping column 0 as the intercept (R `car::vif` convention) |
| `leverage` | `[model]` | Hat-matrix diagonal (accessor; computed during `.lm.fit`) |
| `cooks_distance` | `[model]` | Cook's distance per observation (internally studentized) |
| `dffits` | `[model]` | Standardized change in fitted value when each observation is deleted (externally studentized) |
| `dfbetas` | `[model]` | n × p matrix of standardized coefficient deltas (matches statsmodels `OLSInfluence.dfbetas`) |

### Autocorrelation

| Function | Signature | Returns |
|---|---|---|
| `durbin_watson` | `[model]` | Standard `.htest` dict — DW statistic in [0, 4] plus p-value P(DW <= observed) (`alternative` = `"greater"`) via a beta approximation with exact null mean and variance (~1e-3 from R `lmtest::dwtest` on the bundled `n = 30, p = 4` fixture; accuracy depends on the regression design); O(n p²). Requires `n > p + 1` (raises `'invalid_arg` otherwise) |
| `durbin_watson_alt` | `[model; alt]` | As `durbin_watson` for `` `greater ``; `` `less `` gives 1 − p and `` `two.sided `` gives 2·min(p, 1 − p), as `lmtest::dwtest(alternative=)`. Requires `n > p + 1` (raises `'invalid_arg` otherwise) |

### Heteroskedasticity

| Function | Signature | Returns |
|---|---|---|
| `breusch_pagan` | `[model]` | Standard `.htest` dict — Koenker's studentized LM = n · R² solved via column-pivoted Householder QR with residual scaling (matches statsmodels default for explicit constants and supports implicit constants; returns `statistic = 0f, p_value = 1f` on exact-zero or constant-magnitude residuals; requires `p ≥ 2` and a constant in `X`, raising `'invalid_arg` otherwise) |
| `white_test` | `[model]` | Standard `.htest` dict — auxiliary regression of scaled `e²` on `X` augmented with scaled squares and pairwise cross-products of non-constant columns, solved via column-pivoted Householder QR with `df = rank(X_aug) - 1` (handles collinear indicators, wide designs, and explicit or implicit constants; returns `statistic = 0f, p_value = 1f` on exact-zero or constant-magnitude residuals; requires `p ≥ 2`, a constant in `X`, and at least one non-constant predictor, raising `'invalid_arg` otherwise) |

### Normality of residuals

| Function | Signature | Returns |
|---|---|---|
| `jarque_bera` | `[model]` | Thin wrapper over ``.htest.jarque_bera model`residuals`` |

### Model selection

| Function | Signature | Returns |
|---|---|---|
| `rsquared` | `[model]` | Dictionary `{rsq, adj_rsq}` — centered TSS with `n − 1` when `X` contains an explicit or implicit constant, uncentered TSS with `n` otherwise (returns `0n` for both when TSS ≤ 0, matching statsmodels `OLSResults`) |
| `aic` | `[model]` | Akaike information criterion (full statsmodels formula with normal-error log-likelihood) |
| `bic` | `[model]` | Bayesian information criterion |

### Diagnostic plots

| Function | Signature | Returns |
|---|---|---|
| `residual_data` | `[model]` | Table `(fitted, residuals, std_residuals, leverage, cooks_d)` ready for plotting |

---

## `.opt` — Numerical differentiation, 1D solvers, and multivariate optimisers

Source: `src/optimize.q`. Trailing `opts` dictionaries accept `()!()` (or `` (`$())!() ``) for defaults and signal `'invalid_arg` on non-symbol, duplicate, or unknown keys, or invalid option types. Callables are invoked as `f x` (use q projections to close over data). All minimisers minimise `f[x]`.

### Numerical differentiation

| Function | Signature | Description |
|---|---|---|
| `approx_fprime` | `[f; x; opts]` | Finite-difference derivative, gradient (scalar `f`), or `m × n` Jacobian (vector `f`) matching `statsmodels.tools.numdiff.approx_fprime`. Scalar `x` returns a float scalar (scalar `f`) or 1-D float vector (vector `f`). `opts`: `epsilon` (`0n` for default `eps^(1/2) * max(\|x\|, 0.1)` forward or `eps^(1/3) * max(\|x\|, 0.1)` centered, halved to `epsilon / 2` in centered mode; scalar or vector matching `x`), `centered` (`0b`) |
| `grad` | `[f; x]` | Centered finite-difference derivative, gradient, or Jacobian (calls ``.opt.approx_fprime[f; x; enlist[`centered]!enlist 1b]``; scalar `x` returns a float scalar or 1-D float vector) |
| `approx_hess1` | `[f; x; opts]` | Forward finite-difference `n × n` symmetric Hessian matching `statsmodels.tools.numdiff.approx_hess1` (default step `eps^(1/3) * max(\|x\|, 0.1)`). Scalar `x` returns a `1 × 1` matrix (`0h` of `9h`) and a forward-difference float scalar `grad`. `opts`: `epsilon` (`0n`), `return_grad` (`0b`; when `1b`, returns `` `hess`grad `` dictionary) |
| `approx_hess2` | `[f; x; opts]` | Symmetric forward/backward finite-difference `n × n` Hessian matching `statsmodels.tools.numdiff.approx_hess2` (default step `eps^(1/3) * max(\|x\|, 0.1)`). Scalar `x` returns a `1 × 1` matrix (`0h` of `9h`) and a forward-difference float scalar `grad`. `opts`: `epsilon` (`0n`), `return_grad` (`0b`; when `1b`, returns `` `hess`grad `` dictionary) |
| `approx_hess3` | `[f; x; opts]` | Centered 4-point finite-difference `n × n` symmetric Hessian matching `statsmodels.tools.numdiff.approx_hess3` (default step `eps^(1/4) * max(\|x\|, 0.1)`). Scalar `x` returns a `1 × 1` matrix (`0h` of `9h`). `opts`: `epsilon` (`0n`) |
| `hess` | `[f; x]` | Symmetric finite-difference Hessian (calls `.opt.approx_hess3[f; x; ()!()]`; scalar `x` returns a `1 × 1` matrix) |

### 1D root-finding and minimisation

| Function | Signature | Description |
|---|---|---|
| `brent` | `[f; lo; hi; opts]` | Brent-Dekker scalar root finder on bracket `[lo; hi]` (`lo > hi` allowed) with opposite-sign endpoints (`f[lo]` or `f[hi]` equal to `0f` returns immediately with `iterations = 0`). Signed float infinities (`±0w`) are accepted at endpoints and interior evaluations; `0n`, integer infinities, and non-numeric outputs signal `'invalid_arg` at endpoints, while interior `0n`/integer infinities return `converged: 0b` (`fval: 0n`) and interior non-numeric/vector outputs signal `'invalid_arg`. `opts`: `xtol` (`1e-12`, `> 0`), `rtol` (`4 * eps`, `>= 4 * eps`), `maxiter` (`100`, `>= 0`). Returns `` `x`fval`converged`iterations`message `` |
| `brentq_expanding` | `[f; opts]` | Expanding-bracket Brent root finder for monotonic scalar functions matching `statsmodels.tools.rootfinding.brentq_expanding`. Accepts `±0w` during probing, expansion, and root finding; signals `'invalid_arg` on non-numeric outputs, invalid bounds (`low <= upp`, `sl < su`, `start_low <= 0`, `start_upp >= 0`), invalid options (`xtol > 0`, `factor > 1`, `max_it >= 0`, `maxiter_bq >= 1`), failed bracketing, or non-convergence when `full_output: 0b`. `opts`: `low` (`0n`), `upp` (`0n`), `xtol` (`1e-5`), `start_low` (`0n`), `start_upp` (`0n`), `increasing` (`0N`), `max_it` (`100`), `maxiter_bq` (`100`), `factor` (`10f`), `full_output` (`0b`). Returns scalar root float, or full dictionary `` `x`fval`converged`iterations`message`iterations_expand`start_bounds`brentq_bounds`increasing `` (`increasing` is `0N` when unprobed) when `full_output: 1b` |
| `min1` | `[f; lo; hi; opts]` | Bounded scalar minimiser via Brent's parabolic/golden-section method on `[lo; hi]` (`lo ≤ hi`) matching `scipy.optimize.minimize_scalar(method="bounded")`. Returns `converged: 0b` when `maxiter` function evaluations are exhausted or a non-finite numeric value (`0n`, `±0w`, integer infinity) is encountered; signals `'invalid_arg` on non-numeric or vector outputs. `opts`: `xatol` (`1e-8`, `> 0`), `maxiter` (`500`, `>= 1`). Returns `` `x`fval`converged`iterations`message `` |

### Multivariate optimisers

The reference tests compare final parameters and objective values. Damped Newton, bisection in the Wolfe search, projected L-BFGS and Powell's bounded line minimisation can take different steps and iteration counts from statsmodels and SciPy. Near a nonzero objective's rounding floor, the unbounded Wolfe search can accept an increase of at most `1e-12 * abs f` if the absolute directional derivative falls to at most 40% of its initial magnitude for CG or 90% for the other methods. An increase cannot satisfy the L-BFGS `factr` test.

A positive iteration limit takes precedence over convergence on the last step. With `maxiter` set to zero, gradient methods still check the starting point. Nelder-Mead counts its initial simplex as iteration one for positive budgets and calls back after each simplex update and on the successful tolerance check.

With `gtol` set, Newton accepts a full step if it reduces the largest absolute gradient component and increases the objective by at most `2 * eps * abs f`, where `eps` is machine epsilon. This allowance covers rounding in both objective evaluations. Otherwise Newton uses Armijo backtracking. After an accepted increase, Armijo skips any trial that returns to the previous point.

| Function | Signature | Description |
|---|---|---|
| `newton` | `[f; g; h; x0; opts]` | Damped Newton-Raphson minimiser. `g` or `h` may be `(::)` to fall back to centered finite-difference gradient / 4-point Hessian. Solves `(H + ridge_factor * I) d = -g` via `.la.chol` (falling back to `.la.lstsq` if indefinite/singular, and to steepest descent if non-descent) with Armijo backtracking that rejects non-finite trial steps. Options include `maxiter` (`100`, `>= 0`), `tol` (`1e-8`, `> 0`), optional `gtol` (positive finite numeric scalar), `ridge_factor` (`1e-10`, `>= 0`), and `callback` (`(::)`, optional 1-arg callable invoked after each accepted iteration). By default, a zero gradient or a sufficiently small step signals convergence. With `gtol`, convergence requires `(max abs gopt) <= gtol` at the starting point or after an accepted step. Returns `` `x`fval`converged`iterations`message`gopt `` |
| `bfgs` | `[f; g; x0; opts]` | BFGS quasi-Newton minimiser; `g` may be `(::)` for centered finite-difference gradient. Uses Strong Wolfe line search with Armijo and approximate-Wolfe precision-floor fallbacks (rejecting non-finite trial steps) and a scale-invariant curvature safeguard (`sᵀy > 1e-14 ‖s‖ ‖y‖`). `opts`: `maxiter` (`200`, `>= 0`), `gtol` (`1e-5`, `> 0`), `epsilon` (`0n` / `(::)` auto, or positive finite scalar/vector matching `x0`, with an automatic step if a probe rounds back to its starting coordinate), `callback` (`(::)`). Returns `` `x`fval`converged`iterations`message`gopt`Hinv `` |
| `lbfgs` | `[f; g; x0; opts]` | Limited-memory BFGS minimiser (two-loop recursion with optional box `bounds` projection); `g` may be `(::)` for centered finite-difference gradient (one-sided near bounds or non-finite values, zero on fixed coordinates). Unconstrained problems use Strong Wolfe with Armijo and approximate-Wolfe fallbacks; bounded problems clip `x0` into `[lo; hi]` and use active-set projected two-loop recursion with projected Armijo backtracking. `opts`: `maxiter` (`200`, `>= 0`), `m` (`10`, `>= 1`), `pgtol` (`1e-5`, `> 0`), `factr` (`1e7`, `>= 0`), `bounds` (`(::)`, broadcast `(lo; hi)` pair, or list of `n` `(lo; hi)` pairs with `0n`/`(::)` for unbounded sides), `callback` (`(::)`). Returns `` `x`fval`converged`iterations`message`gopt `` |
| `nm` | `[f; x0; opts]` | Nelder-Mead simplex minimiser matching `scipy.optimize.fmin` coefficients (`[1; 2; 0.5; 0.5]`), initial simplex (`+5%` non-zero / `+0.00025` zero), and stopping criterion; maps non-finite trial evaluations to `+0w`. `opts`: `maxiter` (`500`, `>= 0`), `xtol` (`1e-4`, `> 0`), `ftol` (`1e-4`, `> 0`), `callback` (`(::)`). Returns `` `x`fval`converged`iterations`message `` |
| `cg` | `[f; g; x0; opts]` | Polak-Ribière+ conjugate gradient restarts with steepest descent if the coefficient is negative or the direction loses descent. `gtol` (default `1e-5`) bounds the largest absolute gradient component. |
| `ncg` | `[f; g; h; x0; opts]` | Newton-CG truncates the inner solve on nonpositive curvature. It uses `h[x]` or, for `h=(::)`, differences of gradients along the search direction. `avextol` (default `1e-5`) bounds the mean absolute parameter change. |
| `powell` | `[f; x0; opts]` | Powell's direction-set method brackets each line minimum and calls `.opt.min1`. `xtol` controls line-search precision and `ftol` controls relative objective reduction over a sweep. Both default to `1e-4`. |
| `basinhopping` | `[f; x0; opts]` | Runs a local minimisation followed by `niter` perturbations (default `100`). Each coordinate moves uniformly within ±`stepsize` (default `0.5`). Local `method` accepts `` `bfgs `` (default) or `` `nm ``. An uphill move of size Δ is accepted with probability `exp(-Δ/T)` at temperature `T` (default `1`). Zero temperature rejects uphill moves. Returns the best local minimum found. |
| `fit` | `[f; x0; opts]` | Dispatches `method` (default `` `bfgs ``) to `` `newton`nm`bfgs`lbfgs`cg`ncg`powell`basinhopping`minimize ``. The `` `minimize `` route selects `min_method` from `` `bfgs`lbfgs`nm`powell`cg`ncg `` (default `` `bfgs ``). `score` and `hess` default to `(::)`. The `newton` method accepts the same optional `gtol` as `.opt.newton`. The selected method receives its own options and returns its result dictionary. Dispatching to basin hopping uses local BFGS. |

For `cg`, `ncg`, `powell` and `basinhopping`, `f` takes a nonempty float vector and returns a scalar. `x0` is a finite numeric vector. The gradient `g` returns a matching vector or can be `(::)` for centered differences. An analytic `h` returns a square Hessian. Invalid inputs, derivative shapes and wrong-method options signal `'invalid_arg`.

The three local methods accept a nonnegative integer `maxiter` (default `200`). Tolerances and `stepsize` must be positive. `niter` is a nonnegative integer and `T` is nonnegative. An optional `callback` receives the current vector after each iteration or hop.

All four return `` `x`fval`converged`iterations`message `` (float vector, float, boolean, long, string). A non-finite initial objective or failed search sets `converged` to `0b`. Basin hopping counts hops after the initial local solve. Its success flag indicates completion and gives no guarantee of global optimality.

Basin hopping uses q's random generator. Set the seed with `system "S 202605"` before a call to reproduce a run on the same engine. The `seed` option is unsupported. The step size stays fixed throughout the run.

```q
loss:{sum (x-1 2f)*x-1 2f}
score:{2f*x-1 2f}
hessian:{[x] (2 0f;0 2f)}
show .opt.cg[loss;score;0 0f;()!()]
show .opt.ncg[loss;score;hessian;0 0f;()!()]
show .opt.powell[loss;0 0f;()!()]
show .opt.basinhopping[loss;0 0f;`niter`method!(5;`nm)]
show .opt.fit[loss;0 0f;`method`min_method`score!(`minimize;`cg;score)]
```

---

## `.model` — Model helpers

`src/model.q` uses row-major matrices and flat vectors. Invalid arguments and unknown option keys raise `invalid_arg`. Use `()!()` for default options.

### Information criteria and error IQR

`llf` is the finite log-likelihood. `nobs` is a positive integer and `k` is the nonnegative number of fitted parameters including the intercept. The variance forms take positive `sigma2`, or its finite natural logarithm when `islog` is `1b`. They return log variance plus the corresponding penalty divided by `nobs`. Both AICc forms return `0w` when `nobs − k − 1 ≤ 0`.

| Function | Signature | Result |
|---|---|---|
| `ic` | `[llf;nobs;k]` | Dictionary with float values in `` `aic`bic`hqic`aicc `` order |
| `aic` | `[llf;nobs;k]` | Akaike criterion |
| `bic` | `[llf;nobs;k]` | Bayesian criterion |
| `hqic` | `[llf;nobs;k]` | Hannan–Quinn criterion |
| `aicc` | `[llf;nobs;k]` | Small-sample corrected Akaike criterion |
| `aic_sigma` | `[sigma2;nobs;k;islog]` | Variance AIC |
| `bic_sigma` | `[sigma2;nobs;k;islog]` | Variance BIC |
| `hqic_sigma` | `[sigma2;nobs;k;islog]` | Variance HQIC |
| `aicc_sigma` | `[sigma2;nobs;k;islog]` | Variance AICc |
| `eval_iqr` | `[x1;x2]` | Scalar IQR of `x1-x2` for equal-length nonempty finite vectors. Sorted zero-based quartile indices round to nearest, with ties to even. |

```q
.model.ic[-42.5;16;7]
.model.aic[-42.5;16;7]
.model.bic[-42.5;16;7]
.model.hqic[-42.5;16;7]
.model.aicc[-42.5;16;7]
.model.aic_sigma[2.75;16;7;0b]
.model.bic_sigma[log 2.75;16;7;1b]
.model.hqic_sigma[2.75;16;7;0b]
.model.aicc_sigma[2.75;16;7;0b]
.model.eval_iqr[til 7;7#0f]
```

### Inference from a results dictionary

`m` supplies a length-`p` vector `params`. Intervals use `bse`, summaries also use symbol `names`, `tvalues` and `pvalues`, and contrasts use a `p × p` matrix `cov_params`. By default, inference uses normal and chi-square distributions. With `use_t` set to `1b`, t and F inference requires positive `df_resid_inference` if present, otherwise positive `df_resid`.

For `R beta = r`, `R` is a length-`p` vector or a matrix with `p` columns. `r` has one entry per restriction, or `0f` for all zeros. Widths must match. Individual tests require positive contrast variances and the joint test requires nonzero covariance rank.

| Function | Signature | Result |
|---|---|---|
| `conf_int` | `[m;alpha]` | `p × 2` matrix of lower and upper bounds at confidence level `1 − alpha`, with `0 < alpha < 1` |
| `summary` | `[m]` | Table with columns `` `name`coef`std_err`stat`p_value`ci_lo`ci_hi `` and 95% intervals |
| `t_test` | `[m;R;r]` | Dictionary of `effect`, `sd`, `tvalue` and two-sided `pvalue` vectors, two-column 95% `ci` for the effects, `df` and `use_t` |
| `wald_test` | `[m;R;r]` | Standard test dictionary with `df` equal to the contrast covariance rank, plus `df_denom` (`0n` for chi-square) and `use_f` |

```q
m:`params`bse`cov_params`df_resid!(1 3f;1 2f;(1 0f;0 4f);24f)
m:m,`names`tvalues`pvalues!(`Intercept`x;1 1.5;0.3173105 0.1336144)
.model.conf_int[m;0.05]
.model.summary m
.model.t_test[m;0 1f;0f]
.model.wald_test[m;(1 0f;0 1f);0f]
```

### Design matrices and standardization

`design[t;ycol;xcols]` and `design_opts[t;ycol;xcols;opts]` take a table, a numeric or boolean response column symbol and predictor symbols. Numeric predictors retain their order. Symbol, string, character and boolean predictors expand into `column_level` indicators in sorted level order. By default `add_const` prepends an `Intercept` column, `drop_first` omits each first level and `drop_na` removes rows with nulls or empty strings in the selected columns. All three options are boolean and default to `1b`. Missing columns, duplicate terms, duplicate generated coefficient names, integer or float infinities in the selected columns and an empty sample raise `invalid_arg`.

The result contains float matrix `X`, response vector `y`, symbol vector `names`, zero-based `const_idx` (`0N` if absent) and a `levels` dictionary including reference levels. `term_slices` maps terms to zero-based column indices. `term_factors` maps terms to their factor symbols, with an empty list for the intercept.

| Function | Signature | Result |
|---|---|---|
| `standardize` | `[X;opts]` | Dictionary `` `mean`scale`const_idx`demean`ddof`X `` with fitted shifts and scales and a transformed matrix of the same shape |
| `standardize_apply` | `[tr;X]` | Matrix of new observations transformed with the stored shifts and scales |
| `unstandardize_params` | `[tr;params]` | Coefficient vector on the original scale, with the intercept adjusted when present |

`X` must be a nonempty finite numeric matrix. `ddof` selects sample (`1`, default) or population (`0`) standard deviation and must be below the row count. `const_idx` defaults to `0N` for automatic detection. An explicit zero-based index leaves that column unchanged. Any other zero-scale column raises `invalid_arg`. `demean` defaults to `1b`. With `0b` the stored shifts are zero. New rows and coefficient vectors must match the fitted width. `unstandardize_params` assumes the model matrix holds a unit intercept column at `const_idx`; without one, the coefficients are only rescaled. The same limitation applies in statsmodels.

```q
t:([] y:3 5 7 8;x:1 2 3 4;g:`b`a`a`b)
d:.model.design[t;`y;`x`g]
.model.design_opts[t;`y;`x`g;`add_const`drop_first!00b]
tr:.model.standardize[d`X;()!()]
.model.standardize_apply[tr;enlist 1 5 0f]
.model.unstandardize_params[tr;2 1 0.5]
```

---

## `.mle` — Generic maximum likelihood

`src/mle.q` fits a user-supplied log-likelihood by maximum likelihood, following `statsmodels.base.model.GenericLikelihoodModel`. Invalid arguments and unknown option keys raise `invalid_arg`. Use `()!()` for default options.

| Function | Signature | Result |
|---|---|---|
| `fit` | `[loglike;x0;opts]` | Results dictionary (below) |
| `cov_oim` | `[hessv]` | Symmetric `p × p` covariance `pinv(−hessv)` from the log-likelihood Hessian |
| `cov_opg` | `[score_obs]` | `p × p` covariance `pinv(J'J)` from the `n × p` per-observation score matrix |
| `cov_sandwich` | `[hessv;score_obs]` | `p × p` covariance `H⁻¹ (J'J) H⁻¹` with `H⁻¹ = cov_oim hessv` |

The pseudoinverse maps the null space of the information matrix to zero. A row and column vanish only when the corresponding parameter axis lies entirely in that null space. For example, `.mle.cov_oim[(-1 -1f;-1 -1f)]` gives `0.25` in every entry. The data identify the sum of the coefficients, while their difference can vary freely.

If a coefficient has a component in the null space, its pseudoinverse diagonal does not give a valid variance for individual inference. The fit and `.model.summary` retain the estimate and report null standard errors, test statistics, p-values and confidence limits. Use the covariance for contrasts only when the contrast is orthogonal to the null space.

`loglike[params]` returns the finite log-likelihood at a length-`p` float vector. It may be `(::)` when `loglikeobs` is given, in which case the log-likelihood is the sum of `loglikeobs[params]`.

The optimiser minimises `−loglike / nobs`, as statsmodels does, so `gtol`, `xtol` and `ftol` act on per-observation values. Without `score` the gradient is the centred finite difference `.opt.grad`. Without `hess` the Hessian is `.opt.approx_hess3` of `loglike`.

| Option | Default | Meaning |
|---|---|---|
| `method` | `` `nm `` | One of `` `nm`powell`bfgs`lbfgs`cg`ncg`newton`basinhopping`minimize `` |
| `maxiter` | `500` | Nonnegative iteration limit. For `` `basinhopping `` this sets the number of hops (`niter`). |
| `score` | `(::)` | `score[params]`: gradient of `loglike`, length `p` |
| `hess` | `(::)` | `hess[params]` returns a finite `p × p` Hessian of `loglike`. The fit converts each row to floats. |
| `loglikeobs` | `(::)` | `loglikeobs[params]` returns a finite vector of length `nobs` at every evaluation. Enables `` `opg `` and `` `sandwich `` covariances and the `covjac`/`covjhj` results |
| `nobs` | `0n` | Number of observations. Defaults to `count loglikeobs[x0]` when available and is required otherwise |
| `df_model` | `0n` | Model degrees of freedom. Default is `p − k_constant − k_extra` |
| `k_extra` | `0` | Fitted parameters outside the regression design, such as negative-binomial dispersion |
| `k_constant` | `0` | Number of constants in the model, an integer from 0 to `p − k_extra` |
| `names` | `(::)` | Symbol vector with one name per parameter. Default `` `par0`par1… `` |
| `cov_type` | `` `nonrobust `` | `` `nonrobust ``, `` `oim `` (both `cov_oim`), `` `opg `` or `` `sandwich `` |
| `gtol` | `1e-5` | Gradient tolerance for `` `bfgs ``, `` `cg `` and `` `minimize `` (BFGS). Sets `pgtol` for `` `lbfgs ``. |
| `xtol`, `ftol` | `1e-4` | Parameter and function tolerances for `` `nm `` and `` `powell `` |

The information criteria use `df_model + k_constant + k_extra` parameters. Subtracting this count from `nobs` gives `df_resid` for models with regressors. For a model without regressors, set `k_extra` to `p`. As in statsmodels 0.14.6, the default `df_model` is then `p`, `df_resid` is `nobs − p`, and the criteria count `2p` parameters.

`` `newton `` and `` `ncg `` use the `.opt` tolerances. Inference is normal: `use_t` is `0b`, so `.model.summary`, `.model.conf_int`, `.model.t_test` and `.model.wald_test` accept the result directly.

The result holds the 17 standard keys `` `params`bse`tvalues`pvalues`cov_params`nobs`df_model`df_resid`llf`aic`bic`scale`fittedvalues`resid`converged`method`names `` with `scale` `1f` and empty `fittedvalues` and `resid`, plus:

| Key | Value |
|---|---|
| `hqic`, `aicc` | Hannan–Quinn and small-sample Akaike criteria |
| `use_t`, `k_constant` | `0b` and the option value |
| `hessv` | Hessian of `loglike` at the estimate |
| `cov_type`, `cov_kwds` | Selected covariance and a dictionary with its `description` |
| `mle_retvals` | The `.opt.fit` result: `` `x`fval`converged`iterations`message `` |
| `mle_settings` | `optimizer`, `start_params`, `maxiter` (`niter` for basin hopping) and the tolerances passed to the optimiser |
| `covjac`, `bsejac`, `covjhj`, `bsejhj` | Outer-product and sandwich covariances with their standard errors. Present only with `loglikeobs` |

```q
y:2.1 1.4 3.3 2.8 0.9 2.2 1.7 3.0
nll:{[y;p] sum ((neg 0.5*log 2f*acos -1f)-p 1)-0.5*{x*x}(y-p 0)%exp p 1}
r:.mle.fit[nll[y;];0 0f;`method`nobs`gtol!(`bfgs;count y;1e-8)]
r`params                                  / mean and log standard deviation
.model.summary r
.mle.cov_oim r`hessv
```

---

## Standard test-result dictionary

Every `.htest.*` and `.diag.*` function that returns a hypothesis-test result uses this 6-key dictionary:

| Key | Type | Notes |
|---|---|---|
| `statistic` | float | Scalar numeric test statistic |
| `df` | long, float, pair, or `0n` | Degrees of freedom (long scalar, float scalar for `welch`, 2-element long list for `ftest`/`anova1`, or `0n` when not applicable) |
| `p_value` | float | p-value for the requested alternative |
| `method` | string | Human-readable test name |
| `alternative` | string | `"two.sided"`, `"less"` or `"greater"`, as requested; plain hypothesis tests return `"two.sided"`, except `.diag.durbin_watson` which defaults to `"greater"` |
| `ci` | 2-element float list (`9h`) | 95% CI `(lo; hi)` (finite or `±0w` / domain cap), `(0n; 0w)` / `(-0w; 0n)` when a one-sided `wilcoxon_alt` bound is unachievable, or `(0n; 0n)` when not applicable / not computed |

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

- **One-sided CIs have one estimated bound and one domain boundary.** The t-tests (`ttest1`, `ttest2`, `welch`, `ttest_paired`) return `(lo; 0w)` for `greater` and `(-0w; hi)` for `less`. `ftest` returns `(lo; 0w)` and `(0f; hi)`. `cortest` returns `(lo; 1f)` and `(-1f; hi)`. `proptest` returns `(lo; 1f)` and `(0f; hi)`. Arithmetic on unbounded sides (`-0w`, `0w`) sees infinities; bounded parameters cap at `0f`, `-1f`, or `1f`.
- **`proptest` CI** is the Wilson score interval, no continuity correction, at the one-sided 95% level.
- **`mannwhitney` and `wilcoxon`** return the Hodges-Lehmann CI: `(lo; hi)`, `(lo; 0w)` for `greater` and `(-0w; hi)` for `less`. For `wilcoxon`, when R cannot achieve 95% confidence, two-sided returns `(0n; 0n)` and one-sided sets the unavailable bound to `0n` while retaining the infinite open bound (see [Nonparametric](#nonparametric)). Above 1e7 pairs (`nx·ny` or `n_nz(n_nz+1)/2`), both tests return `(0n; 0n)` for every alternative, including one-sided alternatives. **`ks`** returns `(0n; 0n)` for every alternative.
- **`ks_alt`** statistic is D⁺ = max(Fx − Fy) for `greater` and D⁻ = max(Fy − Fx) for `less`. The one-sided p-value follows scipy's Hodges approximation, not R's `exp(−2nD²)`. For `ks_alt`, `greater` means the ECDF of x lies above that of y, i.e. x tends to be smaller (R and scipy convention).
- **Not included:** `chisq_gof`, `chisq_ind`, `anova1`, `jarque_bera`, `shapiro`, `breusch_pagan` and `white_test` have no one-sided form. `durbin_watson_alt` is listed under [Autocorrelation](#autocorrelation).
