/ test_diagnostics.q -- Tie-out tests for Wave 6 regression diagnostics.
/ Compares .lm.fit + .diag.* against statsmodels reference values in
/ tests/reference/diagnostics.json.
/ Tolerances are 1e-10 unless noted; AIC/BIC use exact statsmodels formulas.

-1 "\n--- Regression Diagnostics Tie-Out ---";

ref:.j.k raze read0 `:tests/reference/diagnostics.json;
ds:ref`dataset;

/ Cast nested lists to flat float matrices (JSON gives general lists).
X:"f"$ds`X;
y:"f"$ds`y;

model:.lm.fit[X;y];

/ ----- OLS fit itself -----
-1 "\n.lm.fit:";
.tst.assert_approx["beta";`float$model`beta;`float$ds`beta;1e-10];
.tst.assert_approx["residuals";`float$model`residuals;`float$ds`residuals;1e-10];
.tst.assert_approx["fitted";`float$model`fitted;`float$ds`fitted;1e-10];
.tst.assert_approx["leverage";`float$model`leverage;`float$ds`leverage;1e-10];
.tst.assert_approx["rss";`float$model`rss;`float$ds`rss;1e-8];
.tst.assert_approx["tss";`float$model`tss;`float$ds`tss;1e-8];

/ ----- VIF -----
-1 "\n.diag.vif:";
.tst.assert_approx["vif";`float$.diag.vif model;`float$ref`vif;1e-10];

/ ----- Cook's distance, DFFITS, DFBETAS -----
-1 "\n.diag.{cooks_distance, dffits, dfbetas}:";
.tst.assert_approx["cooks_distance";`float$.diag.cooks_distance model;`float$ref`cooks_distance;1e-10];
.tst.assert_approx["dffits";`float$.diag.dffits model;`float$ref`dffits;1e-10];
dfb_q:`float$.diag.dfbetas model;
dfb_ref:`float$ref`dfbetas;
.tst.assert_approx["dfbetas";`float$raze dfb_q;`float$raze dfb_ref;1e-10];

/ ----- Durbin-Watson -----
-1 "\n.diag.durbin_watson:";
dw_res:.diag.durbin_watson model;
expected_dw:`float$ref`durbin_watson;
.tst.assert_approx["durbin_watson_stat";`float$dw_res`statistic;expected_dw;1e-10];
/ p-value = P(DW <= d), lmtest::dwtest(alternative="greater"). Reference is R's
/ exact Pan method; the q beta approximation misses it by ~1e-3 at n=30 (tol 2e-3).
.tst.assert_approx["durbin_watson_pvalue vs R exact";`float$dw_res`p_value;`float$ref`durbin_watson_pvalue;2e-3];
/ Fixed-seed Monte Carlo (400k draws): tolerance 5 standard errors
mc:ref`durbin_watson_pvalue_mc;
.tst.assert_approx["durbin_watson_pvalue vs Monte Carlo";`float$dw_res`p_value;`float$mc`p;5f*`float$mc`se];
.tst.assert_equal["durbin_watson alternative";dw_res`alternative;"greater"];

/ n=1000, AR(1) errors. Reference is the exact p-value by Imhof inversion: R's
/ default there is a normal approximation that is 3.7e-5 off, and its exact Pan
/ method fails at n=1000. The beta approximation misses exact by 2.8e-7 (tol 1e-6).
dwl:ref`durbin_watson_large;
nl:count dwl`y;
model_l:.lm.fit[(nl#1f),'"f"$dwl`X;"f"$dwl`y];
dw_l:.diag.durbin_watson model_l;
.tst.assert_approx["durbin_watson_stat n=1000";`float$dw_l`statistic;`float$dwl`durbin_watson;1e-10];
.tst.assert_approx["durbin_watson_pvalue n=1000 vs exact";`float$dw_l`p_value;`float$dwl`exact_pvalue;1e-6];

/ ----- Breusch-Pagan -----
-1 "\n.diag.breusch_pagan:";
bp_res:.diag.breusch_pagan model;
bp_ref:ref`breusch_pagan;
.tst.assert_approx["breusch_pagan statistic";`float$bp_res`statistic;`float$bp_ref`statistic;1e-10];
.tst.assert_approx["breusch_pagan p_value";`float$bp_res`p_value;`float$bp_ref`p_value;1e-10];
.tst.assert_approx["breusch_pagan df";`float$bp_res`df;`float$bp_ref`df;1e-10];

/ ----- White's test -----
-1 "\n.diag.white_test:";
wh_res:.diag.white_test model;
wh_ref:ref`white_test;
.tst.assert_approx["white_test statistic";`float$wh_res`statistic;`float$wh_ref`statistic;1e-10];
.tst.assert_approx["white_test p_value";`float$wh_res`p_value;`float$wh_ref`p_value;1e-10];
.tst.assert_equal["white_test df";`long$wh_res`df;`long$wh_ref`df];
wb:ref`white_binary;
mwb:.lm.fit["f"$wb`X;"f"$wb`y];
wh_bin:.diag.white_test mwb;
.tst.assert_approx["white_test binary statistic";`float$wh_bin`statistic;`float$wb`statistic;1e-10];
.tst.assert_approx["white_test binary p_value";`float$wh_bin`p_value;`float$wb`p_value;1e-10];
.tst.assert_equal["white_test binary df";`long$wh_bin`df;`long$wb`df];
wwc:ref`white_wide_collinear;
mwc:.lm.fit["f"$wwc`X;"f"$wwc`y];
wh_wc:.diag.white_test mwc;
.tst.assert_approx["white_test wide_collinear statistic";`float$wh_wc`statistic;`float$wwc`statistic;1e-10];
.tst.assert_approx["white_test wide_collinear p_value";`float$wh_wc`p_value;`float$wwc`p_value;1e-10];
.tst.assert_equal["white_test wide_collinear df";`long$wh_wc`df;`long$wwc`df];
wwi:ref`white_implicit_const;
mwi:.lm.fit["f"$wwi`X;"f"$wwi`y];
wh_wi:.diag.white_test mwi;
.tst.assert_approx["white_test implicit_const statistic";`float$wh_wi`statistic;`float$wwi`statistic;1e-10];
.tst.assert_approx["white_test implicit_const p_value";`float$wh_wi`p_value;`float$wwi`p_value;1e-10];
.tst.assert_equal["white_test implicit_const df";`long$wh_wi`df;`long$wwi`df];

/ ----- R^2 / adjusted R^2 -----
-1 "\n.diag.rsquared:";
r2_res:.diag.rsquared model;
r2_ref:ref`rsquared;
.tst.assert_approx["rsq";`float$r2_res`rsq;`float$r2_ref`rsq;1e-12];
.tst.assert_approx["adj_rsq";`float$r2_res`adj_rsq;`float$r2_ref`adj_rsq;1e-12];
{[k;c]
  mv:.lm.fit["f"$c`X;"f"$c`y];
  rv:.diag.rsquared mv;
  .tst.assert_approx["rsq(",string[k],")";`float$rv`rsq;`float$c`rsq;1e-12];
  .tst.assert_approx["adj_rsq(",string[k],")";`float$rv`adj_rsq;`float$c`adj_rsq;1e-12]
 }'[key ref`rsquared_variants;value ref`rsquared_variants];

/ ----- AIC / BIC -----
-1 "\n.diag.aic, .diag.bic:";
.tst.assert_approx["aic";`float$.diag.aic model;`float$ref`aic;1e-8];
.tst.assert_approx["bic";`float$.diag.bic model;`float$ref`bic;1e-8];

/ ----- Jarque-Bera on residuals -----
-1 "\n.diag.jarque_bera:";
jb_res:.diag.jarque_bera model;
jb_ref:ref`jarque_bera;
.tst.assert_approx["jarque_bera statistic";`float$jb_res`statistic;`float$jb_ref`statistic;1e-10];
.tst.assert_approx["jarque_bera p_value";`float$jb_res`p_value;`float$jb_ref`p_value;1e-10];

/ ----- residual_data (structure check) -----
-1 "\n.diag.residual_data:";
rd:.diag.residual_data model;
.tst.assert_equal["residual_data columns";cols rd;`fitted`residuals`std_residuals`leverage`cooks_d];
.tst.assert["residual_data row count";(ds`n)=count rd];

/ ----- Ill-conditioned Longley OLS tie-out (cond(X) ~ 4.9e9) -----
-1 "\n.lm.fit on Longley:";
lg:ref`longley;
Xl:"f"$lg`X;
yl:"f"$lg`y;
ml:.lm.fit[Xl;yl];
rel_max:{[a;e] $[(count a)<>count e; 0w; (any null a) or any null e; 0n; max (abs a-e)%1e-12|abs e]};
.tst.assert_approx["longley beta rel_err";rel_max[`float$ml`beta;`float$lg`beta];0f;1e-8];
.tst.assert_approx["longley residuals rel_err";rel_max[`float$ml`residuals;`float$lg`residuals];0f;1e-8];
.tst.assert_approx["longley fitted rel_err";rel_max[`float$ml`fitted;`float$lg`fitted];0f;1e-8];
.tst.assert_approx["longley leverage";`float$ml`leverage;`float$lg`leverage;1e-8];
.tst.assert_approx["longley XtX_inv rel_err";rel_max[`float$raze ml`XtX_inv;`float$raze lg`XtX_inv];0f;1e-8];
.tst.assert_approx["longley dfbetas rel_err";rel_max[`float$raze .diag.dfbetas ml;`float$raze lg`dfbetas];0f;1e-8];
.tst.assert_approx["longley rss rel_err";(abs (`float$ml`rss)-`float$lg`rss)%`float$lg`rss;0f;1e-8];
.tst.assert_approx["longley cooks_distance rel_err";rel_max[`float$.diag.cooks_distance ml;`float$lg`cooks_distance];0f;1e-8];
bpl:.diag.breusch_pagan ml;
bpl_ref:lg`breusch_pagan;
.tst.assert_approx["longley breusch_pagan stat rel_err";(abs (`float$bpl`statistic)-`float$bpl_ref`statistic)%`float$bpl_ref`statistic;0f;1e-8];
.tst.assert_approx["longley breusch_pagan p_value";`float$bpl`p_value;`float$bpl_ref`p_value;1e-8];
whl:.diag.white_test ml;
whl_ref:lg`white_test;
.tst.assert_approx["longley white_test statistic";`float$whl`statistic;`float$whl_ref`statistic;1e-8];
.tst.assert_approx["longley white_test p_value";`float$whl`p_value;`float$whl_ref`p_value;1e-8];
.tst.assert_equal["longley white_test df";`long$whl`df;`long$whl_ref`df];

/ ----- Near-collinear OLS tie-out (cond(X) ~ 2e8, cond(X'X) ~ 1e16) -----
-1 "\n.lm.fit on near-collinear design:";
nc:ref`near_collinear;
mnc:.lm.fit["f"$nc`X;"f"$nc`y];
.tst.assert_approx["near_collinear beta rel_err";rel_max[`float$mnc`beta;`float$nc`beta];0f;1e-7];
.tst.assert_approx["near_collinear leverage";`float$mnc`leverage;`float$nc`leverage;1e-7];
xinv_a:`float$raze mnc`XtX_inv;
xinv_e:`float$raze nc`XtX_inv;
/ At cond(X)~2e8, statsmodels' float64 XtX_inv differs from exact rational (X'X)^-1 by 1.02e-7 on intercept cross-terms (1 2 3 6) and <=1.64e-9 on diag/slope entries (0 4 5 7 8).
.tst.assert_approx["near_collinear XtX_inv diag/slope rel_err";rel_max[xinv_a 0 4 5 7 8;xinv_e 0 4 5 7 8];0f;1e-7];
.tst.assert_approx["near_collinear XtX_inv cross rel_err";rel_max[xinv_a 1 2 3 6;xinv_e 1 2 3 6];0f;3e-7];
.tst.assert_approx["near_collinear dfbetas";`float$raze .diag.dfbetas mnc;`float$raze nc`dfbetas;1e-7];
bpnc:.diag.breusch_pagan mnc;
bpnc_ref:nc`breusch_pagan;
.tst.assert_approx["near_collinear breusch_pagan stat rel_err";(abs (`float$bpnc`statistic)-`float$bpnc_ref`statistic)%`float$bpnc_ref`statistic;0f;1e-7];
.tst.assert_approx["near_collinear breusch_pagan p_value";`float$bpnc`p_value;`float$bpnc_ref`p_value;1e-7];
.tst.assert_equal["near_collinear breusch_pagan df";`long$bpnc`df;`long$bpnc_ref`df];
