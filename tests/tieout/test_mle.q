-1 "\n--- Generic MLE tie-outs ---";
mleRef:.j.k raze read0 `:tests/reference/mle.json;

/ q evaluates right to left, so every subtraction chain is parenthesised.
.tst._mle_norm:{[y;p] sum ((neg 0.5*log 2f*acos -1f)-p 1)-0.5*{x*x}(y-p 0)%exp p 1};
.tst._mle_nb:{[y;X;p]
  mu:exp X mmu p 0 1 2; r:exp neg p 3;
  lg:{.special.lgamma x};
  ((((lg y+r)-lg r)-lg y+1f)+r*log r%r+mu)+y*log mu%r+mu
 };
.tst._mle_ex:{[y;p] ((count y)*log first p)-(first p)*sum y};
.tst._mle_ex_s:{[y;p] enlist (count[y]%first p)-sum y};
.tst._mle_ex_h:{[y;p] enlist enlist neg count[y]%(first p) xexp 2};

/ Compares a q fit with one statsmodels fit; pt is the tolerance on parameters, covariances and p-values.
.tst._mle_check:{[tag;r;c;pt]
  .tst.assert_approx[tag," params";r`params;c`params;pt];
  .tst.assert_approx[tag," bse";r`bse;c`bse;pt];
  .tst.assert_approx[tag," tvalues";r`tvalues;c`tvalues;1e-4];
  .tst.assert_approx[tag," pvalues";r`pvalues;c`pvalues;pt];
  .tst.assert_approx[tag," cov_params";r`cov_params;c`cov_params;pt];
  .tst.assert_approx[tag," hessv";r`hessv;c`hessv;1e-3];
  .tst.assert_approx[tag," llf";r`llf;c`llf;1e-6];
  .tst.assert_approx[tag," aic";r`aic;c`aic;1e-6];
  .tst.assert_approx[tag," bic";r`bic;c`bic;1e-6];
  .tst.assert_approx[tag," hqic";r`hqic;c`hqic;1e-6];
  .tst.assert_approx[tag," aicc";r`aicc;c`aicc;1e-6];
  .tst.assert_approx[tag," nobs";r`nobs;c`nobs;0f];
  .tst.assert_approx[tag," df_model";r`df_model;c`df_model;0f];
  .tst.assert_approx[tag," df_resid";r`df_resid;c`df_resid;0f];
  .tst.assert_equal[tag," converged";r`converged;c`converged];
  .tst.assert_approx[tag," conf_int";.model.conf_int[r;0.05];c`ci;pt];
 };

{[nm]
  c:mleRef[`normal;`fits;nm]; y:`float$mleRef[`normal;`y];
  o:`method`nobs`k_extra!(`$c`method;count y;2);
  o,:c`opts;
  r:.mle.fit[.tst._mle_norm[y;];`float$mleRef[`normal;`x0];o];
  .tst._mle_check["normal ",string nm;r;c;1e-5];
 } each `nm`bfgs;

nbY:`float$mleRef[`negbin;`y]; nbX:`float$/:mleRef[`negbin;`X];
nbc:mleRef`negbin;
nbo:`method`loglikeobs`k_constant`k_extra`gtol`names!(`bfgs;.tst._mle_nb[nbY;nbX;];1;1;1e-8;`b0`b1`b2`lnalpha);
nbr:.mle.fit[(::);`float$nbc`x0;nbo];
.tst._mle_check["negbin";nbr;nbc;1e-5];
.tst.assert_equal["negbin excludes dispersion from model df";nbr `df_model`df_resid;2 76f];
.tst.assert_equal["negbin names";nbr`names;`b0`b1`b2`lnalpha];
.tst.assert_approx["negbin covjac";nbr`covjac;nbc`covjac;1e-5];
.tst.assert_approx["negbin bsejac";nbr`bsejac;nbc`bsejac;1e-5];
.tst.assert_approx["negbin covjhj";nbr`covjhj;nbc`covjhj;1e-5];
.tst.assert_approx["negbin bsejhj";nbr`bsejhj;nbc`bsejhj;1e-5];
.tst.assert_approx["negbin oim equals nonrobust";(.mle.fit[(::);`float$nbc`x0;nbo,enlist[`cov_type]!enlist `oim])`cov_params;nbr`cov_params;1e-12];
{[tag;ct;key_;nbo;nbc]
  r:.mle.fit[(::);`float$nbc`x0;nbo,enlist[`cov_type]!enlist ct];
  .tst.assert_approx["negbin ",tag," cov_params";r`cov_params;nbc key_;1e-5];
  .tst.assert_approx["negbin ",tag," bse";r`bse;nbc`$"bse",3_string key_;1e-5];
  .tst.assert_equal["negbin ",tag," cov_type";r`cov_type;ct];
 }[;;;nbo;nbc] ./: ((("opg";`opg;`covjac);("sandwich";`sandwich;`covjhj)));

/ Inference helpers accept the results dictionary; the contrast fixture was built from statsmodels' own fit.
nbk:nbc`contrast; nbm:nbr; nbm[`params`bse`cov_params]:`float$(nbk[`model]`params;nbk[`model]`bse;nbk[`model]`cov_params);
nbt:.model.t_test[nbr;nbk`R;nbk`r];
.tst.assert_approx["negbin t_test effect";nbt`effect;nbk`effect;1e-5];
.tst.assert_approx["negbin t_test sd";nbt`sd;nbk`sd;1e-5];
.tst.assert_approx["negbin t_test pvalue";nbt`pvalue;nbk`pvalue;1e-5];
.tst.assert_equal["negbin t_test is z";nbt`use_t;0b];
nbw:.model.wald_test[nbr;nbk`R;nbk`r];
.tst.assert_approx["negbin wald statistic";nbw`statistic;nbk`wald;1e-4];
.tst.assert_approx["negbin wald pvalue";nbw`p_value;nbk`wald_p;1e-5];
.tst.assert_equal["negbin summary rows";count .model.summary nbr;4];

exc:mleRef`exponential; exy:`float$exc`y;
exo:`method`nobs`score`hess`k_extra!(`newton;count exy;.tst._mle_ex_s[exy;];.tst._mle_ex_h[exy;];1);
exr:.mle.fit[.tst._mle_ex[exy;];`float$exc`x0;exo];
.tst._mle_check["exponential newton";exr;exc;1e-8];
.tst.assert_approx["exponential closed form";first exr`params;exc`closed_form;1e-8];
