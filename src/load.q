/ load.q — Main loader for qstats library
/ qstats: Statistical Testing & Diagnostics for Q/kdb+
/ License: MIT
/ https://github.com/jsogarro/qstats

/ The modules load from this file's own directory, so \l of this file works from
/ any working directory. `value` on a lambda gives the path of the file that
/ defined it; where q records no path, the modules load from src/ under the
/ working directory. \l rejects spaces ('nyi), while \cd auto-creates missing
/ directories and trims spaces unless verified first and anchored with ./ and /.
{[p]
  d:$[(10h=type p) and 0<count p;{$[count x;x;"/"]} 1_string first ` vs hsym `$$["/"=first p;p;"./",p];"src"];
  if[not 11h=type key hsym `$(d,"/.");'d,". OS reports: No such file or directory"];
  cd:{system "cd ",($["/"=first x;"";"./"]),x,"/."};
  o:system "cd";
  cd d;
  r:@[{system each "l ",/:x;`ok};("linalg.q";"special.q";"distributions.q";"descriptive.q";"tests.q";"diagnostics.q");{x}];
  cd o;
  if[not r~`ok;'r];
 }[{(reverse value x) 2}{}];

-1 "";
-1 "qstats loaded. Namespaces: .special .dist .la .desc .htest .lm .diag";
-1 "  Special functions:";
-1 "    .special.lgamma[z]          — log-gamma function";
-1 "    .special.betainc[x;a;b]     — regularized incomplete beta";
-1 "    .special.gammainc[a;x]      — regularized incomplete gamma";
-1 "  Distributions (PDF/CDF/quantile/random):";
-1 "    .dist.{d|p|q|r}norm         — normal distribution";
-1 "    .dist.{d|p|q|r}chisq        — chi-squared distribution";
-1 "    .dist.{d|p|q|r}t            — Student's t distribution";
-1 "    .dist.{d|p|q|r}f            — F distribution";
-1 "    .dist.{d|p|q|r}unif         — uniform distribution";
-1 "    .dist.{d|p|q|r}beta         — beta distribution";
-1 "    .dist.{d|p|q|r}gamma        — gamma distribution (shape, rate)";
-1 "    .dist.{d|p|q|r}binom        — binomial distribution";
-1 "    .dist.{d|p|q|r}pois         — Poisson distribution";
-1 "    .dist.{d|p|q|r}exp          — exponential distribution (rate)";
-1 "  Descriptive statistics:";
-1 "    .desc.{mean,median,mode,trimmed_mean}";
-1 "    .desc.{var,sd,iqr,mad,cv}";
-1 "    .desc.{skewness,kurtosis,quantile,percentile}";
-1 "    .desc.{cor,spearman,kendall,cov,cov_matrix,cor_matrix}";
-1 "    .desc.{summary,freq,crosstab}";
-1 "  Parametric hypothesis tests:";
-1 "    .htest.{ttest1,ttest2,welch,ttest_paired}";
-1 "    .htest.{ftest,chisq_gof,chisq_ind,anova1}";
-1 "    .htest.{cortest,proptest}";
-1 "  Nonparametric tests:";
-1 "    .htest.{ks,mannwhitney,wilcoxon}";
-1 "    .htest.{shapiro,jarque_bera}";
-1 "  OLS + diagnostics:";
-1 "    .lm.fit[X;y]                -- minimal OLS fit (model dict)";
-1 "    .diag.{vif,cooks_distance,leverage,dfbetas,dffits}";
-1 "    .diag.{durbin_watson,breusch_pagan,white_test,jarque_bera}";
-1 "    .diag.{rsquared,aic,bic,residual_data}";
-1 "";
