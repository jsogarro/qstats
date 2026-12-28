-1 "\n--- Generic MLE unit tests ---";

/ Covariance estimators on matrices with known inverses.
.tst.assert_approx["cov_oim inverts the negative Hessian";.mle.cov_oim[(-2 0f;0 -4f)];(0.5 0f;0 0.25);1e-12];
.tst.assert_approx["cov_oim singular Hessian falls back to the pseudoinverse";.mle.cov_oim[(-2 0f;0 0f)];(0.5 0f;0 0f);1e-12];
.tst.assert_approx["cov_opg inverts the outer product";.mle.cov_opg[(1 0f;0 1f;1 0f;0 2f)];(0.5 0f;0 0.2);1e-12];
.tst.assert_approx["cov_sandwich equals oim when J'J = -H";.mle.cov_sandwich[(-2 0f;0 -4f);((sqrt 2f;0f);(0f;2f))];(0.5 0f;0 0.25);1e-12];
sandJ:(1 0f;0 1f;1 0f;0 1f);
.tst.assert_approx["cov_sandwich is H^-1 (J'J) H^-1";.mle.cov_sandwich[(-1 0f;0 -2f);sandJ];(2 0f;0 0.5);1e-12];
.tst.assert_throws["cov_oim non-square";{.mle.cov_oim[(1 2f;3 4f;5 6f)]}];
.tst.assert_throws["cov_oim non-finite";{.mle.cov_oim[(1 0w;0 1f)]}];
.tst.assert_throws["cov_opg empty";{.mle.cov_opg[()]}];
.tst.assert_throws["cov_sandwich width mismatch";{.mle.cov_sandwich[(-1 0f;0 -2f);(1 0 0f;0 1 0f)]}];

/ A quadratic log-likelihood has the maximum 1 2 and Hessian -diag(2,8) (n=10).
mq:{[p] neg (sum ((p 0)-1f)*((p 0)-1f))+4f*((p 1)-2f)*((p 1)-2f)};
mqo:enlist[`nobs]!enlist 10;
r:.mle.fit[mq;0 0f;mqo];
.tst.assert_equal["result keys";key r;`params`bse`tvalues`pvalues`cov_params`nobs`df_model`df_resid`llf`aic`bic`scale`fittedvalues`resid`converged`method`names`hqic`aicc`use_t`k_constant`hessv`cov_type`cov_kwds`mle_retvals`mle_settings];
.tst.assert_approx["quadratic params";r`params;1 2f;1e-4];
.tst.assert_approx["quadratic hessian";r`hessv;(-2 0f;0 -8f);1e-5];
.tst.assert_approx["quadratic covariance";r`cov_params;(0.5 0f;0 0.125);1e-5];
.tst.assert_equal["defaults: method nm";r`method;`nm];
.tst.assert_equal["defaults: names";r`names;`par0`par1];
.tst.assert_equal["defaults: scale";r`scale;1f];
.tst.assert_equal["defaults: z inference";r`use_t;0b];
.tst.assert_equal["defaults: no fitted values";(r`fittedvalues;r`resid);((();()))];
.tst.assert_equal["defaults: nonrobust covariance";r`cov_type;`nonrobust];
.tst.assert_equal["defaults: df";(r`nobs;r`df_model;r`df_resid;r`k_constant);(10;2f;8f;0)];
.tst.assert_equal["retvals are the optimiser result";key r`mle_retvals;key .opt.nm[mq;0 0f;()!()]];
.tst.assert_equal["nobs is a long";type r`nobs;-7h];
.tst.assert_approx["quadratic aic";r`aic;(neg 2f*r`llf)+4f;1e-12];
.tst.assert_equal["summary row count";count .model.summary r;2];
.tst.assert_approx["conf_int midpoints";avg each .model.conf_int[r;0.05];r`params;1e-10];

/ Every supported optimiser reaches the maximum.
{[m]
  r:.mle.fit[mq;0 0f;`nobs`method!(10;m)];
  .tst.assert_approx["method ",string m;r`params;1 2f;1e-3];
  .tst.assert_equal["method ",(string m)," recorded";r`method;m];
 } each `nm`powell`bfgs`lbfgs`cg`ncg`newton`minimize;
basinFit:.mle.fit[mq;0 0f;`nobs`method`maxiter!(10;`basinhopping;2)];
.tst.assert_approx["method basinhopping";basinFit`params;1 2f;1e-3];
.tst.assert_equal["basinhopping iteration limit";basinFit[`mle_retvals;`iterations];2];
.tst.assert_approx["analytic score and Hessian";(.mle.fit[mq;0 0f;mqo,`method`score`hess!(`newton;{[p] -2 -8f*p-1 2f};{[p] (-2 0f;0 -8f)})])`params;1 2f;1e-9];
.tst.assert_throws["analytic Hessian must match parameter count";{.mle.fit[mq;0 0f;`nobs`hess!(10;{[p] enlist enlist -2f})]}];
.tst.assert_throws["Newton rejects a nonfinite analytic Hessian";{.mle.fit[mq;0 0f;`nobs`method`hess!(10;`newton;{[p] (-2 0w;0 -8f)})]}];
intHess:.mle.fit[mq;0 0f;`nobs`hess!(10;{[p] (-2 0;0 -8)})];
.tst.assert_equal["analytic Hessian has float rows";type each intHess`hessv;9 9h];

/ k_constant and df_model feed the degrees of freedom and the information criteria.
r:.mle.fit[mq;0 0f;mqo,`k_constant`df_model!(1;5)];
.tst.assert_approx["df_model option and k_constant: df_resid";r`df_resid;4f;0f];
.tst.assert_approx["df_model option and k_constant: aic";r`aic;(neg 2f*r`llf)+12f;1e-12];
r:.mle.fit[mq;0 0f;mqo,enlist[`k_constant]!enlist 1];
.tst.assert_equal["default df_model is params minus constants";(r`df_model;r`df_resid);(1f;8f)];

/ loglike may be (::) when loglikeobs is given; the score Jacobian then feeds the covariance options.
loObs:{[p] neg ((p 0)-0 1 2 3f)*((p 0)-0 1 2 3f)};
r:.mle.fit[(::);enlist 0f;`loglikeobs`method!(loObs;`bfgs)];
.tst.assert_approx["loglikeobs only: params";r`params;enlist 1.5;1e-4];
.tst.assert_equal["loglikeobs only: nobs from the observations";r`nobs;4];
.tst.assert_equal["loglikeobs only: score_obs keys present";`covjac`bsejac`covjhj`bsejhj in key r;1111b];
.tst.assert_approx["loglikeobs only: oim";r`cov_params;enlist enlist 0.125;1e-6];
r2:.mle.fit[(::);enlist 0f;`loglikeobs`method`cov_type!(loObs;`bfgs;`opg)];
.tst.assert_approx["opg cov_params equals covjac";r2`cov_params;r2`covjac;1e-12];
r3:.mle.fit[(::);enlist 0f;`loglikeobs`method`cov_type!(loObs;`bfgs;`sandwich)];
.tst.assert_approx["sandwich cov_params equals covjhj";r3`cov_params;r3`covjhj;1e-12];
.tst.assert_equal["cov_type recorded";r3`cov_type;`sandwich];
.tst.assert_equal["no covjac without loglikeobs";(`covjac in key .mle.fit[mq;0 0f;mqo]);0b];

flat:{[p] neg ((p 0)-1f)*((p 0)-1f)};
.tst.assert_throws["loglikeobs disagrees with nobs";{.mle.fit[(::);enlist 0f;`loglikeobs`nobs!(loObs;100)]}];
shrinkingObs:{[p] $[0f=first p;-1 0f;enlist flat p]};
.tst.assert_throws["loglikeobs shrinks during fit";{.mle.fit[(::);enlist 0f;enlist[`loglikeobs]!enlist shrinkingObs]}];
.tst.assert_throws["loglikeobs shrinks before differentiation";{.mle.fit[flat;enlist 0f;enlist[`loglikeobs]!enlist shrinkingObs]}];
nullObs:{[p] (flat p;$[first[p] within 0.0001 0.1;0n;0f])};
.tst.assert_throws["sum cannot hide null contributions";{.mle.fit[(::);enlist 0f;enlist[`loglikeobs]!enlist nullObs]}];

/ A flat direction makes the Hessian singular.
r:.mle.fit[flat;0.5 0.5;`nobs`method!(10;`bfgs)];
.tst.assert_approx["singular Hessian: covariance";r`cov_params;(0.5 0f;0 0f);1e-5];
.tst.assert_approx["singular Hessian: identified bse";first r`bse;sqrt 0.5;1e-5];
.tst.assert_equal["singular Hessian: unavailable inference";last each r `bse`tvalues`pvalues;3#0n];
aliasFit:.mle.fit[{[p] neg 0.5*(sum p) xexp 2};1 -1f;`nobs`hess!(10;{[p] (-1 -1f;-1 -1f)})];
.tst.assert_equal["only the sum is identified";aliasFit`bse;2#0n];
flatSummary:.model.summary r;
.tst.assert_equal["singular summary retains coefficients";flatSummary`coef;r`params];
.tst.assert_equal["singular summary leaves flat inference null";(last flatSummary) `std_err`stat`p_value`ci_lo`ci_hi;5#0n];

/ Inference helpers take the results dictionary directly.
.tst.assert_equal["t_test df is the residual df";(.model.t_test[r;(1 0f);0f])`df;8f];
wald:.model.wald_test[.mle.fit[mq;0 0f;mqo];(1 0f;0 1f);0 0f];
.tst.assert_equal["wald_test uses chi-square";wald`use_f;0b];

/ Validation.
.tst.assert_throws["unknown cov_type";{.mle.fit[mq;0 0f;`nobs`cov_type!(10;`hc0)]}];
.tst.assert_throws["opg needs loglikeobs";{.mle.fit[mq;0 0f;`nobs`cov_type!(10;`opg)]}];
.tst.assert_throws["sandwich needs loglikeobs";{.mle.fit[mq;0 0f;`nobs`cov_type!(10;`sandwich)]}];
.tst.assert_throws["nobs required without loglikeobs";{.mle.fit[mq;0 0f;()!()]}];
.tst.assert_throws["nobs must be positive";{.mle.fit[mq;0 0f;enlist[`nobs]!enlist 0]}];
.tst.assert_throws["unknown option";{.mle.fit[mq;0 0f;`nobs`bogus!(10;1)]}];
.tst.assert_throws["unknown method";{.mle.fit[mq;0 0f;`nobs`method!(10;`bogus)]}];
.tst.assert_throws["loglike must be callable";{.mle.fit[1f;0 0f;enlist[`nobs]!enlist 10]}];
.tst.assert_throws["loglike or loglikeobs required";{.mle.fit[(::);0 0f;enlist[`nobs]!enlist 10]}];
.tst.assert_throws["x0 must be finite";{.mle.fit[mq;0 0n;enlist[`nobs]!enlist 10]}];
.tst.assert_throws["names length";{.mle.fit[mq;0 0f;`nobs`names!(10;enlist `a)]}];
.tst.assert_throws["names must be symbols";{.mle.fit[mq;0 0f;`nobs`names!(10;1 2)]}];
.tst.assert_throws["score must be callable";{.mle.fit[mq;0 0f;`nobs`score!(10;1f)]}];
.tst.assert_throws["hess must be callable";{.mle.fit[mq;0 0f;`nobs`hess!(10;1f)]}];
.tst.assert_throws["loglikeobs must be callable";{.mle.fit[mq;0 0f;`nobs`loglikeobs!(10;1f)]}];
.tst.assert_throws["negative k_constant";{.mle.fit[mq;0 0f;`nobs`k_constant!(10;-1)]}];
.tst.assert_throws["constants exceed parameters";{.mle.fit[flat;enlist 0f;`nobs`k_constant!(10;2)]}];
.tst.assert_throws["extra parameters cannot be constants";{.mle.fit[mq;0 0f;`nobs`k_constant`k_extra`df_model!(10;2;1;0)]}];
.tst.assert_throws["negative df_model";{.mle.fit[mq;0 0f;`nobs`df_model!(10;-1)]}];
.tst.assert_throws["gtol must be positive";{.mle.fit[mq;0 0f;`nobs`gtol!(10;0f)]}];
.tst.assert_throws["opts must be a dictionary";{.mle.fit[mq;0 0f;1]}];
