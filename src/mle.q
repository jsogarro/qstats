/ mle.q — Generic maximum likelihood (statsmodels GenericLikelihoodModel)
/ License: MIT

.mle.validate:{[chk;msg]
  if[not chk;'`$"invalid_arg: ",msg]
 };

.mle._METHODS:`newton`nm`bfgs`lbfgs`cg`ncg`powell`basinhopping`minimize;
.mle._DEFS:`method`maxiter`score`hess`loglikeobs`nobs`df_model`k_constant`k_extra`names`cov_type`gtol`xtol`ftol!(`nm;500;(::);(::);(::);0n;0n;0;0;(::);`nonrobust;1e-5;1e-4;1e-4);
.mle._DESC:`nonrobust`oim`opg`sandwich!(
  "Standard errors from the inverse of the negative Hessian of the log-likelihood";
  "Standard errors from the inverse of the negative Hessian of the log-likelihood";
  "Standard errors from the inverse of the outer product of the score contributions";
  "Standard errors from the inverse Hessian sandwiched around the outer product of the score contributions");

.mle._jacobian:{[J] .la._check_rect_finite[J;"score_obs must be a finite observations x parameters matrix"]};
.mle._outer:{[J] (flip J) mmu J};

/ A coefficient is unidentified if its axis projects onto the discarded singular vectors.
.mle._information:{[A]
  k:count A; tol:k*.la._EPS;
  sd:.la._svd_raw[A;1b];
  rk:.la._eff_rank[sd`s;tol];
  missing:$[rk=k;`long$();where tol<max each abs rk _/: sd`v];
  C:.la._pinv_from_svd[sd;k;k;tol];
  (0.5*C+flip C;missing)
 };
.mle._bse:{[C;missing] @[sqrt .la.diag C;missing;:;0n]};

/ @desc Covariance from the observed information, pinv(-H)
/ @param hessv:float[][] — Hessian of the log-likelihood at the estimate
/ @return float[][] — symmetric p x p covariance
.mle.cov_oim:{[hessv]
  H:.la._check_sq_invalid[hessv;"hessv must be a square finite matrix"];
  first .mle._information neg H
 };

/ @desc Covariance from the outer product of the score contributions, pinv(J'J)
/ @param score_obs:float[][] — n x p matrix of per-observation scores
/ @return float[][] — p x p covariance
.mle.cov_opg:{[score_obs]
  .la.pinv .mle._outer .mle._jacobian score_obs
 };

/ @desc Sandwich covariance H^-1 (J'J) H^-1
/ @param hessv:float[][] — Hessian of the log-likelihood at the estimate
/ @param score_obs:float[][] — n x p matrix of per-observation scores
/ @return float[][] — p x p covariance
.mle.cov_sandwich:{[hessv;score_obs]
  J:.mle._jacobian score_obs;
  C:.mle.cov_oim hessv;
  .mle.validate[(count C)=count first J;"score_obs width differs from hessv"];
  (C mmu .mle._outer J) mmu C
 };

.mle._hessian:{[hs;p]
  H:.la._check_sq_invalid[hs p;"hess must return a finite square matrix"];
  .mle.validate[(count p)=count H;"Hessian size must match parameter count"];
  H
 };

.mle._optional_fn:{[v;nm]
  if[not v~(::);.mle.validate[.opt._is_callable v;nm," must be callable or (::)"]]
 };

.mle._count:{[v;nm;lo]
  .mle.validate[.opt._is_fin_int v;nm," must be an integer"];
  .mle.validate[v>=lo;nm," must be >= ",string lo];
  `long$v
 };

/ Optimiser options statsmodels passes for the method; the others use the .opt defaults.
.mle._optimiser_opts:{[o]
  m:o`method;
  limit:$[m=`basinhopping;`niter;`maxiter];
  base:enlist[limit]!enlist .opt._opt_int_ge[o;`maxiter;500;0];
  gt:.opt._opt_flt_gt[o;`gtol;1e-5;0f];
  xt:.opt._opt_flt_gt[o;`xtol;1e-4;0f];
  ft:.opt._opt_flt_gt[o;`ftol;1e-4;0f];
  $[m in `nm`powell;base,`xtol`ftol!(xt;ft);
    m in `bfgs`cg`minimize;base,enlist[`gtol]!enlist gt;
    m=`lbfgs;base,enlist[`pgtol]!enlist gt;
    base]
 };

/ @desc Maximum likelihood fit of a user log-likelihood (GenericLikelihoodModel.fit)
/ @param loglike:fn — loglike[params] returns the log-likelihood; (::) when loglikeobs is given
/ @param x0:float[] — start parameters
/ @param opts:dict — method (`nm), maxiter (500), score, hess, loglikeobs, nobs, df_model, k_constant (0), k_extra (0), names, cov_type (`nonrobust), gtol, xtol, ftol
/ @return dict — the standard results dictionary plus hqic, aicc, use_t, k_constant, hessv, cov_type, cov_kwds, mle_retvals, mle_settings
.mle.fit:{[loglike;x0;opts]
  o:.la._parse_opts[opts;.mle._DEFS];
  x:.opt._prep_x0 x0;
  k:count x;
  m:o`method; ct:o`cov_type; sc:o`score; hs:o`hess; lg:o`loglikeobs;
  .mle.validate[$[-11h=type m;m in .mle._METHODS;0b];"unknown method"];
  .mle.validate[$[-11h=type ct;ct in key .mle._DESC;0b];"unknown cov_type"];
  .mle._optional_fn[sc;"score"]; .mle._optional_fn[hs;"hess"]; .mle._optional_fn[lg;"loglikeobs"];
  .mle.validate[(ct in `nonrobust`oim) or not lg~(::);"cov_type ",(string ct)," requires loglikeobs"];
  .mle.validate[(.opt._is_callable loglike) or (loglike~(::)) and not lg~(::);"loglike must be callable, or (::) when loglikeobs is given"];
  n:o`nobs;
  if[.opt._is_missing n;
    .mle.validate[not lg~(::);"nobs is required unless loglikeobs is given"];
    v:lg x;
    .mle.validate[.opt._is_fin_vec v;"loglikeobs must return a finite vector"];
    n:count v];
  n:.mle._count[n;"nobs";1];
  if[not lg~(::);
    lg:.opt._eval_vec[lg;;n];
    if[not .opt._is_missing o`nobs;lg x]];
  ll:$[loglike~(::);{[g;p] sum g p}[lg;];loglike];
  kc:.mle._count[o`k_constant;"k_constant";0];
  ke:.mle._count[o`k_extra;"k_extra";0];
  .mle.validate[ke<=k;"k_extra exceeds parameter count"];
  .mle.validate[kc<=k-ke;"k_constant exceeds the number of regression parameters"];
  / Without exog statsmodels sets df_model before adding all p parameters to k_extra.
  extraDF:$[ke=k;0;ke];
  dm:$[.opt._is_missing o`df_model;k-kc+extraDF;.mle._count[o`df_model;"df_model";0]];
  df:dm+kc+extraDF;
  nm:o`names;
  nm:$[nm~(::);`$"par",/:string til k;(),nm];
  .mle.validate[(11h=type nm) and k=count nm;"names must be one symbol per parameter"];
  ro:.mle._optimiser_opts o;
  / statsmodels minimises -loglike/nobs, so the stopping rules act on per-observation values.
  sn:`float$n;
  f:{[ll;n;p] neg (ll p)%n}[ll;sn];
  g:$[sc~(::);{[ll;n;p] neg .opt.grad[ll;p]%n}[ll;sn];{[sc;n;p] neg (`float$sc p)%n}[sc;sn]];
  if[not hs~(::);hs:.mle._hessian[hs;]];
  h:$[hs~(::);(::);{[hs;n;p] neg (hs p)%n}[hs;sn]];
  r:.opt.fit[f;x;(`method`score`hess!(m;g;h)),ro];
  xo:r`x;
  llf:`float$ll xo;
  hv:$[hs~(::);.mle._hessian[.opt.hess[ll;];xo];hs xo];
  J:$[lg~(::);();.opt.approx_fprime[lg;xo;enlist[`centered]!enlist 1b]];
  (cv;missing):.mle._information neg hv;
  if[not lg~(::);
    outer:.mle._outer .mle._jacobian J;
    (cj;missingJ):.mle._information outer;
    ch:(cv mmu outer) mmu cv;
    if[ct=`opg;cv:cj];
    if[ct=`sandwich;cv:ch]];
  se:.mle._bse[cv;$[ct=`opg;missingJ;missing]];
  tv:xo%se;
  ic:.model.ic[llf;n;dm+kc+ke];
  res:`params`bse`tvalues`pvalues`cov_params`nobs`df_model`df_resid`llf`aic`bic`scale`fittedvalues`resid`converged`method`names!(xo;se;tv;2f*.dist.pnorm[neg abs tv;0f;1f];cv;n;`float$dm;`float$n-df;llf;ic`aic;ic`bic;1f;();();r`converged;m;nm);
  res,:`hqic`aicc`use_t`k_constant`hessv`cov_type`cov_kwds`mle_retvals`mle_settings!(ic`hqic;ic`aicc;0b;kc;hv;ct;enlist[`description]!enlist .mle._DESC ct;r;(`optimizer`start_params!(m;x)),ro);
  if[not lg~(::);
    res,:`covjac`bsejac`covjhj`bsejhj!(cj;.mle._bse[cj;missingJ];ch;.mle._bse[ch;missing])];
  res
 };
