/ load.q — Main loader for qstats library
/ qstats: Statistical Testing & Diagnostics for Q/kdb+
/ License: MIT
/ https://github.com/jsogarro/qstats

/ The modules load from this file's own directory, so \l of this file works from
/ any working directory. `value` on a lambda gives the path of the file that
/ defined it; where q records no path, the modules load from src/ under the
/ working directory. Verify each module file via stat before loading, load
/ directly when the path has no whitespace, and use anchored \cd only when
/ spaces are present.
{[p]
  ms:("linalg.q";"special.q";"distributions.q";"descriptive.q";"tests.q";"diagnostics.q";"optimize.q";"model.q";"mle.q"); ld:{system each "l ",/:x};
  d:$[(10h=type p) and 0<count p;{$[count x;x;enlist "/"]} 1_string first ` vs hsym `$$["/"=first p;p;"./",p];"src"];
  da:$[d~enlist "/";"";d];
  a:$[("/"=first d) or d like "./*";da;"./",da];
  if[count m:where not -11h=type each key each hsym `$a,/:"/",/:ms;'(da,"/",ms first m),". OS reports: No such file or directory"];
  pq:(99h=type @[value;".z.v";0]) and 100h=type @[value;".help.i.r";0];
  if[(not any d in "\t\n\r") and (not " " in d) or pq and not (d,"/") like "* /*";:ld a,/:"/",/:ms];
  o:system "cd";
  if[any (d,o) in "\t\n\r";'($[any d in "\t\n\r";d;o])," (control whitespace in path)"];
  if[pq;'d," (trailing space in path)"];
  cd:{system "cd ",($["/"=first x;"";"./"]),($[x~enlist "/";"";x]),"/."};
  cd d;
  r:@[{x y;`ok}[ld];"./",/:ms;{x}];
  cd o;
  if[not r~`ok;'r];
 }[{(reverse value x) 2}{}];

if[not (((system "d")=`.m) or (string system "d") like ".m.*") or (1b~@[value;".Q._qstats_quiet";0b]) or {(0<count x) and not x~enlist "0"} getenv `QSTATS_QUIET;
  -1 "";
  -1 "qstats loaded. Namespaces: .special .dist .la .desc .htest .lm .diag .opt .model .mle";
  -1 "  Special functions:";
  -1 "    .special.lgamma[z]          — log-gamma function";
  -1 "    .special.betainc[x;a;b]     — regularized incomplete beta";
  -1 "    .special.gammainc[a;x]      — regularized incomplete gamma";
  -1 "    .special.{erf,erfc,erfinv,erfcinv}";
  -1 "  Distributions (PDF/PMF, CDF, quantile, random):";
  -1 "    .dist.{d|p|q|r}norm         — normal distribution";
  -1 "    .dist.{d|p|q|r}chisq        — chi-squared distribution";
  -1 "    .dist.{d|p|q|r}t            — Student's t distribution";
  -1 "    .dist.{d|p|q|r}f            — F distribution";
  -1 "    .dist.{d|p|q|r}unif         — uniform distribution";
  -1 "    .dist.{d|p|q|r}beta         — beta distribution";
  -1 "    .dist.{d|p|q|r}gamma        — gamma distribution (shape, rate)";
  -1 "    .dist.{d|p|q|r}binom        — binomial distribution (PMF)";
  -1 "    .dist.{d|p|q|r}pois         — Poisson distribution (PMF)";
  -1 "    .dist.{d|p|q|r}exp          — exponential distribution (rate)";
  -1 "  Linear algebra:";
  -1 "    .la.{diag,diag_matrix,trace,det,solve}";
  -1 "    .la.{crossprod,outer,eye,is_symmetric}";
  -1 "    .la.{cond,power_iter,eigen_jacobi,eigh}";
  -1 "    .la.{qr,qr_full,solve_tri,solve_tri_lower,chol,logdet}";
  -1 "    .la.{svd,lstsq,lstsq_rcond,pinv,rank}";
  -1 "    .la.{logdet_symm,matrix_sqrt,stationary_solve,transf_constraints}";
  -1 "    .la.{pinv_ext,matrix_rank,fullrank,isestimable}";
  -1 "  Descriptive statistics:";
  -1 "    .desc.{mean,median,mode,trimmed_mean}";
  -1 "    .desc.{var,sd,iqr,mad,cv}";
  -1 "    .desc.{skewness,kurtosis,quantile,percentile}";
  -1 "    .desc.{cor,spearman,kendall,cov,cov_matrix,cor_matrix}";
  -1 "    .desc.{summary,freq,crosstab}";
  -1 "  Parametric hypothesis tests:";
  -1 "    .htest.{ttest1,ttest2,welch,ttest_paired} (+ _alt)";
  -1 "    .htest.{ftest,cortest,proptest} (+ _alt)";
  -1 "    .htest.{chisq_gof,chisq_ind,anova1}";
  -1 "  Nonparametric tests + estimators:";
  -1 "    .htest.{ks,mannwhitney,wilcoxon} (+ _alt)";
  -1 "    .htest.{hl_shift,hl_pseudomedian}";
  -1 "    .htest.{shapiro,jarque_bera}";
  -1 "  OLS + diagnostics:";
  -1 "    .lm.fit[X;y]                -- minimal OLS fit (model dict)";
  -1 "    .diag.{vif,cooks_distance,leverage,dfbetas,dffits}";
  -1 "    .diag.{durbin_watson,durbin_watson_alt} (default alt: greater)";
  -1 "    .diag.{breusch_pagan,white_test,jarque_bera}";
  -1 "    .diag.{rsquared,aic,bic,residual_data}";
  -1 "  Optimisation & numerical differentiation:";
  -1 "    .opt.{approx_fprime,grad,approx_hess1,approx_hess2,approx_hess3,hess}";
  -1 "    .opt.{brent,brentq_expanding,min1}";
  -1 "    .opt.{newton,bfgs,lbfgs,nm,cg,ncg,powell,basinhopping,fit}";
  -1 "  Model helpers:";
  -1 "    .model.{ic,aic,bic,hqic,aicc,eval_iqr}";
  -1 "    .model.{aic_sigma,bic_sigma,hqic_sigma,aicc_sigma}";
  -1 "    .model.{conf_int,summary,t_test,wald_test}";
  -1 "    .model.{design,design_opts}";
  -1 "    .model.{standardize,standardize_apply,unstandardize_params}";
  -1 "  Generic maximum likelihood:";
  -1 "    .mle.fit[loglike;x0;opts]   -- results dict with oim/opg/sandwich covariance";
  -1 "    .mle.{cov_oim,cov_opg,cov_sandwich}";
  -1 ""];
