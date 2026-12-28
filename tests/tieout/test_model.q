-1 "\n--- Model helpers tie-outs ---";
mh:.j.k raze read0 `:tests/reference/model_helpers.json;

{[c]
  ll:c`llf; n:`long$c`n; k:`long$c`k;
  tag:"criteria n=",string n;
  ic:.model.ic[ll;n;k];
  .tst.assert_equal[tag," keys";key ic;`aic`bic`hqic`aicc];
  .tst.assert_approx[tag;value ic;c`ic;1e-10];
  vals:(.model.aic[ll;n;k];.model.bic[ll;n;k];.model.hqic[ll;n;k];.model.aicc[ll;n;k]);
  .tst.assert_approx[tag," individual";vals;c`ic;1e-10];
  {[tag;n;k;c;b]
    v:$[b;log c`variance;c`variance];
    vals:(.model.aic_sigma[v;n;k;b];.model.bic_sigma[v;n;k;b];.model.hqic_sigma[v;n;k;b];.model.aicc_sigma[v;n;k;b]);
    .tst.assert_approx[tag," sigma islog=",string b;vals;c`sigma;1e-10];
   }[tag;n;k;c;] each 01b;
 } each mh`criteria;

{[c]
  .tst.assert_approx["eval_iqr n=",string count c`x;.model.eval_iqr[c`x;c`y];c`iqr;1e-10];
 } each mh`iqr;

{[nm]
  tag:string nm; c:mh nm; m:c`model; m[`names]:`$m`names;
  .tst.assert_approx[tag," 80% CI";.model.conf_int[m;0.2];c`ci80;1e-6];
  ci:.model.conf_int[m;0.05];
  / Longley's intercept SE is 890420. SciPy's t quantile is off at p=.975, df=9, so q vs the stored
  / reference differs by up to 3.4e-11 per endpoint (measured); the check is per-endpoint relative error.
  start:`long$nm=`longley;
  if[start;.tst.assert_approx[tag," intercept CI rel";max abs[(first ci)-first c`ci]%abs first c`ci;0f;1e-10]];
  .tst.assert_approx[tag," 95% CI";start _ ci;start _ c`ci;1e-6];
  tab:.model.summary m;
  .tst.assert_equal[tag," summary";tab;([] name:m`names;coef:m`params;std_err:m`bse;stat:m`tvalues;p_value:m`pvalues;ci_lo:ci[;0];ci_hi:ci[;1])];
  tt:.model.t_test[m;c`R;c`r];
  .tst.assert_equal[tag," contrast keys";key tt;`effect`sd`tvalue`pvalue`ci`df`use_t];
  .tst.assert_equal[tag," contrast use_t";tt`use_t;m`use_t];
  .tst.assert_approx[tag," contrast df";tt`df;m`df_resid;0f];
  .tst.assert_approx[tag," effect";tt`effect;c`effect;1e-6];
  .tst.assert_approx[tag," sd";tt`sd;c`sd;1e-6];
  .tst.assert_approx[tag," statistic";tt`tvalue;c`tvalue;1e-6];
  .tst.assert_approx[tag," pvalue";tt`pvalue;c`pvalue;1e-9];
  .tst.assert_approx[tag," contrast CI";tt`ci;c`test_ci;1e-6];
  w:.model.wald_test[m;c`R;c`r];
  .tst.assert_equal[tag," Wald keys";key w;`statistic`df`p_value`method`alternative`ci`df_denom`use_f];
  .tst.assert_equal[tag," Wald use_f";w`use_f;m`use_t];
  .tst.assert_approx[tag," Wald df";w`df;2;0f];
  .tst.assert_approx[tag," Wald statistic";w`statistic;c`wald;1e-6];
  .tst.assert_approx[tag," Wald pvalue";w`p_value;c`wald_p;1e-9];
 } each `longley`logit;

{[nm]
  tag:"standardize ",string nm; c:mh[`transforms;nm];
  tr:.model.standardize[c`data;()!()];
  .tst.assert_equal[tag," keys";key tr;`mean`scale`const_idx`demean`ddof`X];
  .tst.assert_equal[tag," constant";tr`const_idx;$[nm=`intercept;0;0N]];
  .tst.assert_approx[tag," mean";tr`mean;c`mean;1e-10];
  .tst.assert_approx[tag," scale";tr`scale;c`scale;1e-10];
  .tst.assert_approx[tag," X";tr`X;c`X;1e-10];
  .tst.assert_approx[tag," apply";.model.standardize_apply[tr;c`new];c`applied;1e-10];
  .tst.assert_approx[tag," params";.model.unstandardize_params[tr;c`params];c`original;1e-10];
 } each `intercept`no_const;
