/ test_diagnostics_validation.q -- Validation + sanity tests for Wave 6.

-1 "\n--- Regression Diagnostics Validation ---";

-1 "\n.lm._qr_piv:";
qr_e0:.lm._qr_piv ();
.tst.assert_equal[".lm._qr_piv empty rows rank=0";qr_e0`rank;0];
qr_e1:.lm._qr_piv (();());
.tst.assert_equal[".lm._qr_piv empty cols rank=0";qr_e1`rank;0];

-1 "\n.lm.fit:";
.tst.assert_throws[".lm.fit X/y length mismatch";{.lm.fit[(2 2)#1 2 3 4f;1 2 3f]}];
.tst.assert_throws[".lm.fit n<=p (singular)";{.lm.fit[(2 2)#1 2 3 4f;1 2f]}];
.tst.assert_equal[".lm.fit rejects 1-D X";.tst._throws_msg {.lm.fit[1 2 3 4f;2 4 6 8f]};"invalid_arg: X must be a non-empty 2-D numeric matrix"];
.tst.assert_equal[".lm.fit rejects p=0 X";.tst._throws_msg {.lm.fit[(();();());1 2 3f]};"invalid_arg: X must be a rectangular 2-D numeric matrix"];
.tst.assert_equal[".lm.fit rejects ragged X";.tst._throws_msg {.lm.fit[(1 2f;1 2 3f;1 4f;1 5f);1 2 3 4f]};"invalid_arg: X must be a rectangular 2-D numeric matrix"];
.tst.assert_equal[".lm.fit rejects empty X";.tst._throws_msg {.lm.fit[();1 2f]};"invalid_arg: X must be a non-empty 2-D numeric matrix"];
.tst.assert_equal[".lm.fit rejects empty y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f);`float$()]};"invalid_arg: y must be a non-empty 1-D numeric vector"];
.tst.assert_equal[".lm.fit rejects empty () y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f);()]};"invalid_arg: y must be a non-empty 1-D numeric vector"];
.tst.assert_equal[".lm.fit rejects (::) y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f);(::)]};"invalid_arg: y must be a non-empty 1-D numeric vector"];
.tst.assert_equal[".lm.fit rejects lambda y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f);{x}]};"invalid_arg: y must be a non-empty 1-D numeric vector"];
.tst.assert_equal[".lm.fit rejects (::) row in X";.tst._throws_msg {.lm.fit[((::);1 2f;1 3f);1 2 3f]};"invalid_arg: X must be a rectangular 2-D numeric matrix"];
.tst.assert_equal[".lm.fit rejects lambda row in X";.tst._throws_msg {.lm.fit[({x};1 2f;1 3f);1 2 3f]};"invalid_arg: X must be a rectangular 2-D numeric matrix"];
.tst.assert_equal[".lm.fit rejects 0n in X";.tst._throws_msg {.lm.fit[((1f;0n);(1f;1f);(1f;2f);(1f;3f));100 2 4 6f]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects 0n in y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f;1 4f);(1f;0n;3f;4f)]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects +0w in X";.tst._throws_msg {.lm.fit[((1f;0w);(1f;1f);(1f;2f);(1f;3f));1 2 3 4f]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects -0w in X";.tst._throws_msg {.lm.fit[((1f;-0w);(1f;1f);(1f;2f);(1f;3f));1 2 3 4f]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects +0w in y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f;1 4f);(1f;0w;3f;4f)]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects -0w in y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f;1 4f);(1f;-0w;3f;4f)]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects 0W in X";.tst._throws_msg {.lm.fit[((1;0W);(1;1);(1;2);(1;3));1 2 3 4]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects -0W in X";.tst._throws_msg {.lm.fit[((1;-0W);(1;1);(1;2);(1;3));1 2 3 4]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects 0W in y";.tst._throws_msg {.lm.fit[(1 1;1 2;1 3;1 4);1 0W 3 4]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects 0Wi in X";.tst._throws_msg {.lm.fit[((1i;0Wi);(1i;1i);(1i;2i);(1i;3i));1 2 3 4f]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects 0Wh in y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f;1 4f);1 0W 3 4h]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects mixed 0h 0W in X";.tst._throws_msg {.lm.fit[((1f;0W);(1f;1f);(1f;2f);(1f;3f));1 2 3 4f]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects mixed 0h 0Wi in X";.tst._throws_msg {.lm.fit[((1f;0Wi);(1f;1f);(1f;2f);(1f;3f));1 2 3 4f]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects mixed 0h 0Wh in X";.tst._throws_msg {.lm.fit[((1f;0Wh);(1f;1f);(1f;2f);(1f;3f));1 2 3 4f]};"invalid_arg: X and y must be finite"];
.tst.assert_equal[".lm.fit rejects non-numeric 0h y";.tst._throws_msg {.lm.fit[(1 1f;1 2f;1 3f);(1f;`a)]};"invalid_arg: y must be a non-empty 1-D numeric vector"];
m_x308:.lm.fit[((1f;1e308);(1f;-1e308);(1f;1e308);(1f;-1e308));3e307 1e307 3e307 1e307f];
.tst.assert_approx[".lm.fit 1e308 X intercept rel_err";(abs (m_x308[`beta] 0)-2e307)%2e307;0f;1e-12];
.tst.assert_approx[".lm.fit 1e308 X slope";m_x308[`beta] 1;0.1;1e-12];
.tst.assert_equal[".lm.fit rejects collinear X (n>p)";.tst._throws_msg {.lm.fit[flip (1 1 1 1f;1 2 3 4f;2 4 6 8f);1 2 3 4f]};"invalid_arg: design matrix X is rank-deficient"];
.tst.assert_equal[".lm.fit rejects zero-column X (n>p)";.tst._throws_msg {.lm.fit[flip (1 1 1 1f;0 0 0 0f);1 2 3 4f]};"invalid_arg: design matrix X is rank-deficient"];
mdl_int:.lm.fit[(1 1;1 2;1 3;1 4;1 5);3 5 7 9 11];
.tst.assert_approx[".lm.fit integer X and y beta";mdl_int`beta;1 2f;1e-12];
.tst.assert_equal[".lm.fit integer y stored as float";type mdl_int`y;9h];

-1 "\n.diag sanity checks:";

/ Simple regression with known answer: y = 2x + 1 + small deterministic noise.
/ Deterministic noise via sin(x*0.7) avoids relying on \S seed semantics that
/ aren't portable across kdb versions.
N:50;
x_col:`float$1+til N;
y_col:1f+(2f*x_col)+0.1*sin x_col*0.7;
X_design:flip ((N#1f);x_col);
mdl:.lm.fit[X_design;y_col];

.tst.assert["beta length matches p";(count mdl`beta)=mdl`p];
.tst.assert["residuals sum ~ 0 (intercept included)";(abs sum mdl`residuals)<1e-10];
.tst.assert["fitted = X mmu beta";(max abs (X_design mmu mdl`beta)-mdl`fitted)<1e-12];
.tst.assert["leverage sums to p";(abs (mdl`p)-(sum mdl`leverage))<1e-10];

/ rsquared should be very high for tightly fit linear data
r2:.diag.rsquared mdl;
.tst.assert["rsq > 0.999 on perfectly linear data";(r2`rsq)>0.999];
.tst.assert["adj_rsq <= rsq";(r2`adj_rsq)<=r2`rsq];
/ Constant y (n=5 and n=6 where avg rounds by 1 ULP) -> tss = 0f -> 0n/0n
m_c5:.lm.fit[flip (5#1f;1 2 3 4 5f;sin 1 2 3 4 5f);5#3.7f];
r2_c5:.diag.rsquared m_c5;
.tst.assert_equal["rsq constant y (n=5) is 0n";r2_c5`rsq;0n];
.tst.assert_equal["adj_rsq constant y (n=5) is 0n";r2_c5`adj_rsq;0n];
m_c6:.lm.fit[flip (6#1f;1 2 3 4 5 6f;sin 1 2 3 4 5 6f);6#3.7f];
r2_c6:.diag.rsquared m_c6;
.tst.assert_equal["rsq constant y (n=6) is 0n";r2_c6`rsq;0n];
.tst.assert_equal["adj_rsq constant y (n=6) is 0n";r2_c6`adj_rsq;0n];
m_znc:.lm.fit[flip (1 2 3 4 5f;sin 1 2 3 4 5f);5#0f];
r2_znc:.diag.rsquared m_znc;
.tst.assert_equal["rsq zero y no-const is 0n";r2_znc`rsq;0n];
.tst.assert_equal["adj_rsq zero y no-const is 0n";r2_znc`adj_rsq;0n];
/ Near-1 R^2 adjusted R^2 avoids 1f - r2 cancellation
m_n1:`X`y`n`p`rss`tss!((1 1f;1 2f;1 3f);1 2 3f;10001;10000;5e-17;1f);
r2_n1:.diag.rsquared m_n1;
.tst.assert_approx["adj_rsq near-1 avoids 1-r2 cancellation";r2_n1`adj_rsq;1f-5e-13;1e-15];
/ High-offset non-constant y inside kdb+ 1e-14 relative band (not treated as constant)
y_ho:1e15+0 2 2 4f;
m_ho:.lm.fit[flip (4#1f;-1 -1 1 1f);y_ho];
r2_ho:.diag.rsquared m_ho;
.tst.assert_equal["tss high-offset non-constant y";m_ho`tss;8f];
.tst.assert_approx["rsq high-offset non-constant y";r2_ho`rsq;0.5;1e-15];
.tst.assert_approx["adj_rsq high-offset non-constant y";r2_ho`adj_rsq;0.25;1e-15];
m_ho2:.lm.fit[flip (5#1f;1 2 3 4 5f);1e15+0 1 3 2 4f];
.tst.assert_equal["tss high-offset y_ho2 = 10";m_ho2`tss;10f];
r2_ho2:.diag.rsquared m_ho2;
.tst.assert_approx["rsq high-offset y_ho2";r2_ho2`rsq;0.81;1e-12];
.tst.assert_approx["adj_rsq high-offset y_ho2";r2_ho2`adj_rsq;0.7466666666666667;1e-12];
/ Extreme ~1e308 y (overflows .la._norm2, avg yf, and yt=yf-mu unless scaled)
r2_y308:.diag.rsquared .lm.fit[(1 -1f;1 -1f;1 1f;1 1f);1e308*1 -1 1 -1f];
.tst.assert_approx["rsq scaled y=1e308";r2_y308`rsq;0f;1e-12];
.tst.assert_approx["adj_rsq scaled y=1e308";r2_y308`adj_rsq;-0.5;1e-12];
r2_y308_ovf:.diag.rsquared .lm.fit[(1 -1f;1 -1f;1 1f;1 1f);1e308*1 1 1 -1f];
.tst.assert_approx["rsq scaled y=1e308 sum overflow";r2_y308_ovf`rsq;1f%3f;1e-12];
.tst.assert_approx["adj_rsq scaled y=1e308 sum overflow";r2_y308_ovf`adj_rsq;0f;1e-12];
r2_y308_asym:.diag.rsquared .lm.fit[(1 -1f;1 -1f;1 1f;1 1f);(-1.15e308;-1.15e308;-1.15e308;1.35e308)];
.tst.assert_approx["rsq asymmetric ~1e308 y";r2_y308_asym`rsq;1f%3f;1e-12];
.tst.assert_approx["adj_rsq asymmetric ~1e308 y";r2_y308_asym`adj_rsq;0f;1e-12];
/ .lm.fit Q^T y overflow guard & tiny-X + large-y fitted fallback
m_c308:.lm.fit[enlist each 4#1f;4#1e308];
.tst.assert_approx["lm.fit 4#1e308 beta";(first m_c308`beta)%1e308;1f;1e-14];
.tst.assert_equal["lm.fit 4#1e308 zero residuals";m_c308`residuals;4#0f];
m_q10:.lm.fit[flip (10#1f;`float$til 10);1e308*0.5+0.04*til 10];
.tst.assert_approx["lm.fit n=10 8.6e307 beta[0]";(m_q10[`beta] 0)%5e307;1f;1e-13];
.tst.assert_approx["lm.fit n=10 8.6e307 beta[1]";(m_q10[`beta] 1)%4e306;1f;1e-13];
m_txly:.lm.fit[((1f;-1e-200);(1f;0f);(1f;1e-200);(1f;2e-200));(-1e200;0f;1e200;2e200)];
.tst.assert["lm.fit tiny-X large-y fitted finite";all {not (null x) or 0w=abs x} m_txly`fitted];
/ .lm._qr_piv rank type (-7h) and tiny trailing column norm guard
qr_t1:.lm._qr_piv flip ((1f;0f;0f;0f);(1f;1e-200;0f;0f);(1f;0f;0f;0f));
.tst.assert_equal["_qr_piv rank is long (-7h)";type qr_t1`rank;-7h];
.tst.assert_equal["_qr_piv tiny trailing norm rank=1";qr_t1`rank;1];
/ ._has_const rank consistency (no false positive on near-constant, no false negative on ill-conditioned implicit constant)
A_hc_fp:flip (1f+1e-11*1 -1 1 -1 1 -1f;1 1 2 2 3 3f);
.tst.assert_equal["_has_const rejects near-constant non-spanning X";.diag._has_const A_hc_fp;0b];
x_hc_ic:-2 -1 0 1 2 3f;
X_hc_ic:flip (x_hc_ic;1f+1e7*x_hc_ic);
.tst.assert_equal["_has_const accepts ill-conditioned implicit constant";.diag._has_const X_hc_ic;1b];
/ Scaled y (overflow and underflow of rss/tss) with and without constant
r2_bigy:.diag.rsquared .lm.fit[X_design;1e160*y_col];
r2_tinyy:.diag.rsquared .lm.fit[X_design;1e-165*y_col];
.tst.assert_approx["rsq scaled y=1e160 (const)";r2_bigy`rsq;r2`rsq;1e-10];
.tst.assert_approx["adj_rsq scaled y=1e160 (const)";r2_bigy`adj_rsq;r2`adj_rsq;1e-10];
.tst.assert_approx["rsq scaled y=1e-165 (const)";r2_tinyy`rsq;r2`rsq;1e-10];
.tst.assert_approx["adj_rsq scaled y=1e-165 (const)";r2_tinyy`adj_rsq;r2`adj_rsq;1e-10];
X_nc:flip (x_col;sin x_col);
r2_nc:.diag.rsquared .lm.fit[X_nc;y_col];
r2_nc_big:.diag.rsquared .lm.fit[X_nc;1e160*y_col];
r2_nc_tiny:.diag.rsquared .lm.fit[X_nc;1e-165*y_col];
.tst.assert_approx["rsq scaled y=1e160 (no-const)";r2_nc_big`rsq;r2_nc`rsq;1e-10];
.tst.assert_approx["adj_rsq scaled y=1e160 (no-const)";r2_nc_big`adj_rsq;r2_nc`adj_rsq;1e-10];
.tst.assert_approx["rsq scaled y=1e-165 (no-const)";r2_nc_tiny`rsq;r2_nc`rsq;1e-10];
.tst.assert_approx["adj_rsq scaled y=1e-165 (no-const)";r2_nc_tiny`adj_rsq;r2_nc`adj_rsq;1e-10];

/ AIC/BIC return floats
.tst.assert["aic is finite";not null .diag.aic mdl];
.tst.assert["bic is finite";not null .diag.bic mdl];
.tst.assert["bic > aic when n > exp(2)";(.diag.bic mdl)>.diag.aic mdl];

/ Durbin-Watson returns a dict with statistic, p_value, etc.
/ DW statistic is in [0, 4]. p_value is in [0, 1].
dw_res:.diag.durbin_watson mdl;
.tst.assert["dw has statistic";`statistic in key dw_res];
.tst.assert["dw has p_value";`p_value in key dw_res];
dw_stat:dw_res`statistic;
dw_pval:dw_res`p_value;
.tst.assert["dw statistic in [0, 4]";((dw_stat)>=0f) and dw_stat<=4f];
.tst.assert["dw p_value in [0, 1]";((dw_pval)>=0f) and dw_pval<=1f];
/ n = p + 1 leaves one residual degree of freedom: the null distribution of DW is a point mass
.tst.assert_equal["dw rejects n = p + 1";@[.diag.durbin_watson;.lm.fit[(1 1f;1 2f;1 4f);1 2.5 2f];::];"invalid_arg: durbin_watson needs n > p + 1"];

/ Cook's distance / DFFITS / DFBETAS shapes
.tst.assert["cooks_distance length = n";N=count .diag.cooks_distance mdl];
.tst.assert["dffits length = n";N=count .diag.dffits mdl];
dfb:.diag.dfbetas mdl;
.tst.assert["dfbetas shape = (n, p)";((count dfb)=N) and (count first dfb)=mdl`p];
/ dfbetas p=1 shape and scale invariance across extreme predictor/response scales
mdl_p1:.lm.fit[enlist each x_col;y_col];
dfb_p1:.diag.dfbetas mdl_p1;
.tst.assert["dfbetas p=1 shape = (n, 1)";((count dfb_p1)=N) and all 1=count each dfb_p1];
.tst.assert["dfbetas p=1 finite";all {not (null x) or 0w=abs x} raze dfb_p1];
X_wh2:flip (N#1f;x_col;sin x_col);
dfb_base:.diag.dfbetas .lm.fit[X_wh2;y_col];
dfb_bigx:.diag.dfbetas .lm.fit[flip (N#1f;1e160*x_col;sin x_col);y_col];
dfb_tinyx:.diag.dfbetas .lm.fit[flip (N#1f;1e-160*x_col;sin x_col);y_col];
dfb_bigy:.diag.dfbetas .lm.fit[X_wh2;1e160*y_col];
dfb_tinyy:.diag.dfbetas .lm.fit[X_wh2;1e-160*y_col];
.tst.assert_approx["dfbetas scaled x=1e160";raze dfb_bigx;raze dfb_base;1e-10];
.tst.assert_approx["dfbetas scaled x=1e-160";raze dfb_tinyx;raze dfb_base;1e-10];
.tst.assert_approx["dfbetas scaled y=1e160";raze dfb_bigy;raze dfb_base;1e-10];
.tst.assert_approx["dfbetas scaled y=1e-160";raze dfb_tinyy;raze dfb_base;1e-10];
dfb_exact:.diag.dfbetas .lm.fit[X_design;N#0f];
.tst.assert["dfbetas exact-zero fit shape = (n, p)";((count dfb_exact)=N) and all (mdl`p)=count each dfb_exact];
.tst.assert["dfbetas exact-zero fit all 0n";all null raze dfb_exact];
dfb_nl:.diag.dfbetas .lm.fit[(1 1f;1 2f;1 3f;1 4f);3 5 7 9f];
.tst.assert["dfbetas noiseless exact fit all 0n";all null raze dfb_nl];
/ Deterministic clamp check via synthetic model dict (architecture-independent)
m_clamp:`X`residuals`leverage`n`p!((1 1f;1 2f;1 3f;1 4f);1 0 0 0f;0.5 0.5 0.5 0.5f;4;2);
dfb_clamp:.diag.dfbetas m_clamp;
.tst.assert["dfbetas clamps negative sigma_ext^2 to +-0w on row 0";all 0w=abs dfb_clamp 0];
/ n = p + 1 leaves 0 deleted residual df -> all 0n for dfbetas and dffits
m_np1:.lm.fit[(1 1f;1 2f;1 4f);2 5 6f];
.tst.assert["dfbetas n=p+1 all 0n";all null raze .diag.dfbetas m_np1];
.tst.assert["dffits n=p+1 all 0n";all null .diag.dffits m_np1];
/ Deleted-variance cancellation (outlier 1e9 -> exact DFBETAS[3;0] = 499999999)
dfb_out:.diag.dfbetas .lm.fit[enlist each 4#1f;1 2 3 1e9f];
.tst.assert_approx["dfbetas outlier deleted-variance cancellation";(dfb_out[3;0])%499999999f;1f;1e-10];
/ Deleted rank loss at leverage ~ 1 -> undefined (0n) row
dfb_rl:.diag.dfbetas .lm.fit[flip (4#1f;0 0 0 1f);1 2 5 9f];
.tst.assert["dfbetas leverage-1 rank loss row is 0n";all null dfb_rl 3];
/ Downstream diagnostics scale invariance at 1e160 * y (cooks, dffits, residual_data, aic/bic)
m_sc_base:.lm.fit[enlist each 4#1f;1 2 3 4f];
m_sc_big:.lm.fit[enlist each 4#1f;1e160*1 2 3 4f];
.tst.assert_approx["cooks_distance scaled y=1e160";.diag.cooks_distance m_sc_big;.diag.cooks_distance m_sc_base;1e-12];
.tst.assert_approx["dffits scaled y=1e160";.diag.dffits m_sc_big;.diag.dffits m_sc_base;1e-12];
.tst.assert_approx["residual_data std_residuals scaled y=1e160";(.diag.residual_data m_sc_big)`std_residuals;(.diag.residual_data m_sc_base)`std_residuals;1e-12];
.tst.assert["aic scaled y=1e160 finite";(not null .diag.aic m_sc_big) and 0w>abs .diag.aic m_sc_big];
.tst.assert["bic scaled y=1e160 finite";(not null .diag.bic m_sc_big) and 0w>abs .diag.bic m_sc_big];

/ VIF length = p - 1 (excludes intercept)
vifs:.diag.vif mdl;
.tst.assert["vif length = p - 1";(count vifs)=(mdl`p)-1];

/ residual_data row count + columns
rd:.diag.residual_data mdl;
.tst.assert["residual_data has n rows";N=count rd];
.tst.assert_equal["residual_data column order";cols rd;`fitted`residuals`std_residuals`leverage`cooks_d];

/ breusch_pagan edge cases & validation
mdl_exact:.lm.fit[X_design;N#0f];
bp_exact:.diag.breusch_pagan mdl_exact;
.tst.assert_equal["breusch_pagan exact-fit statistic = 0";bp_exact`statistic;0f];
.tst.assert_equal["breusch_pagan exact-fit p_value = 1";bp_exact`p_value;1f];
x_ce:1 1 2 2 3 3f;
mdl_ce:.lm.fit[flip (6#1f;x_ce);(1f+2f*x_ce)+1 -1 1 -1 1 -1f];
bp_ce:.diag.breusch_pagan mdl_ce;
.tst.assert_equal["breusch_pagan constant-e^2 statistic = 0";bp_ce`statistic;0f];
.tst.assert_equal["breusch_pagan constant-e^2 p_value = 1";bp_ce`p_value;1f];
.tst.assert_equal["breusch_pagan rejects p=1";.tst._throws_msg {.diag.breusch_pagan .lm.fit[enlist each N#1f;y_col]};"invalid_arg: breusch_pagan requires at least two columns including a constant"];
.tst.assert_equal["breusch_pagan rejects model without constant";.tst._throws_msg {.diag.breusch_pagan .lm.fit[flip (x_col;sin x_col);y_col]};"invalid_arg: breusch_pagan requires a constant in X"];
bp_base:.diag.breusch_pagan mdl;
bp_scaled:.diag.breusch_pagan .lm.fit[X_design;1e160*y_col];
.tst.assert_approx["breusch_pagan scaled-e statistic";bp_scaled`statistic;bp_base`statistic;1e-10];
.tst.assert_approx["breusch_pagan scaled-e p_value";bp_scaled`p_value;bp_base`p_value;1e-10];
bp_tinyx:.diag.breusch_pagan .lm.fit[flip (N#1f;1e-200*x_col);y_col];
.tst.assert_approx["breusch_pagan tiny-x statistic";bp_tinyx`statistic;bp_base`statistic;1e-10];
.tst.assert_approx["breusch_pagan tiny-x p_value";bp_tinyx`p_value;bp_base`p_value;1e-10];
bp_tinye:.diag.breusch_pagan .lm.fit[X_design;1e-200*y_col];
.tst.assert_approx["breusch_pagan tiny-e statistic";bp_tinye`statistic;bp_base`statistic;1e-10];
.tst.assert_approx["breusch_pagan tiny-e p_value";bp_tinye`p_value;bp_base`p_value;1e-10];
d_imp:`float$(til N) mod 2;
bp_exp_c:.diag.breusch_pagan .lm.fit[flip (N#1f;d_imp;x_col);y_col];
bp_imp_c:.diag.breusch_pagan .lm.fit[flip (d_imp;1f-d_imp;x_col);y_col];
.tst.assert_equal["breusch_pagan implicit-const df";bp_imp_c`df;bp_exp_c`df];
.tst.assert_approx["breusch_pagan implicit-const statistic";bp_imp_c`statistic;bp_exp_c`statistic;1e-10];
.tst.assert_approx["breusch_pagan implicit-const p_value";bp_imp_c`p_value;bp_exp_c`p_value;1e-10];
m_het4:.lm.fit[(32#enlist 1 -1f),32#enlist 1 1f;(32#1 -1f),(1f+4e-15)*32#1 -1f];
bp_het4:.diag.breusch_pagan m_het4;
.tst.assert_approx["breusch_pagan 4e-15 step statistic";bp_het4`statistic;64f;1e-10];
.tst.assert_equal["breusch_pagan 4e-15 step df";bp_het4`df;1];
.tst.assert_approx["breusch_pagan 4e-15 step p_value rel_err";(bp_het4`p_value)%1.2441921148543513e-15;1f;1e-10];
wh_het4:.diag.white_test m_het4;
.tst.assert_approx["white_test 4e-15 step statistic";wh_het4`statistic;64f;1e-10];
.tst.assert_equal["white_test 4e-15 step df";wh_het4`df;1];
.tst.assert_approx["white_test 4e-15 step p_value rel_err";(wh_het4`p_value)%1.2441921148543513e-15;1f;1e-10];
/ Exact constant and linear fits must not trigger false heteroskedasticity (P3-10)
x20_ex:"f"$til 20;
m_ex_c:.lm.fit[flip (20#1f;x20_ex);20#3.7f];
.tst.assert_equal["breusch_pagan exact const y stat=0";(.diag.breusch_pagan m_ex_c)`statistic;0f];
.tst.assert_equal["white_test exact const y stat=0";(.diag.white_test m_ex_c)`statistic;0f];
m_ex_l:.lm.fit[flip (20#1f;x20_ex);1f+2f*x20_ex];
.tst.assert_equal["breusch_pagan exact linear y stat=0";(.diag.breusch_pagan m_ex_l)`statistic;0f];
.tst.assert_equal["white_test exact linear y stat=0";(.diag.white_test m_ex_l)`statistic;0f];
/ Homoskedastic u centering must not fabricate signal via avg u rounding (P3-11)
s_hom:1f+2.220446049250313e-16;
m_hom:.lm.fit[flip (120#1f;(60#-1f),60#1f);120#(1 -1 1 -1f,s_hom,neg s_hom)];
.tst.assert_approx["breusch_pagan homoskedastic shifted-u stat=0";(.diag.breusch_pagan m_hom)`statistic;0f;1e-12];
.tst.assert_approx["white_test homoskedastic shifted-u stat=0";(.diag.white_test m_hom)`statistic;0f;1e-12];
/ Non-finite residuals in synthetic model dict must raise invalid_arg (P3-02)
m_rnan:.lm.fit[flip (6#1f;1 2 3 4 5 6f);2 3 5 4 6 8f];
m_rnan[`residuals]:(1f;-1f;0n;2f;-2f;0f);
.tst.assert_equal["breusch_pagan rejects 0n residuals";.tst._throws_msg {.diag.breusch_pagan m_rnan};"invalid_arg: residuals must be finite"];
.tst.assert_equal["white_test rejects 0n residuals";.tst._throws_msg {.diag.white_test m_rnan};"invalid_arg: residuals must be finite"];
/ White test translation invariance: x -> 1e8 + x preserves df and statistic (P3-13)
x7_tr:-3 -2 -1 0 1 2 3f;
wh_tr0:.diag.white_test .lm.fit[flip (7#1f;x7_tr);x7_tr*x7_tr];
wh_tr1:.diag.white_test .lm.fit[flip (7#1f;1e8+x7_tr);x7_tr*x7_tr];
.tst.assert_equal["white_test translation preserves df=2";wh_tr1`df;wh_tr0`df];
.tst.assert_approx["white_test translation preserves statistic";wh_tr1`statistic;wh_tr0`statistic;1e-8];

/ white_test edge cases & validation
wh_exact:.diag.white_test mdl_exact;
.tst.assert_equal["white_test exact-fit statistic = 0";wh_exact`statistic;0f];
.tst.assert_equal["white_test exact-fit p_value = 1";wh_exact`p_value;1f];
wh_ce:.diag.white_test mdl_ce;
.tst.assert_equal["white_test constant-e^2 statistic = 0";wh_ce`statistic;0f];
.tst.assert_equal["white_test constant-e^2 p_value = 1";wh_ce`p_value;1f];
wh_base:.diag.white_test .lm.fit[X_wh2;y_col];
wh_bigx:.diag.white_test .lm.fit[flip (N#1f;1e160*x_col;sin x_col);y_col];
.tst.assert_equal["white_test scaled predictor df=5";wh_bigx`df;5];
.tst.assert_approx["white_test scaled predictor statistic";wh_bigx`statistic;wh_base`statistic;1e-8];
.tst.assert_approx["white_test scaled predictor p_value";wh_bigx`p_value;wh_base`p_value;1e-8];
wh_bige:.diag.white_test .lm.fit[X_wh2;1e160*y_col];
.tst.assert_approx["white_test scaled-e statistic";wh_bige`statistic;wh_base`statistic;1e-8];
.tst.assert_approx["white_test scaled-e p_value";wh_bige`p_value;wh_base`p_value;1e-8];
wh_tinyx:.diag.white_test .lm.fit[flip (N#1f;1e-200*x_col;sin x_col);y_col];
.tst.assert_equal["white_test tiny-x df=5";wh_tinyx`df;5];
.tst.assert_approx["white_test tiny-x statistic";wh_tinyx`statistic;wh_base`statistic;1e-8];
.tst.assert_approx["white_test tiny-x p_value";wh_tinyx`p_value;wh_base`p_value;1e-8];
wh_tinye:.diag.white_test .lm.fit[X_wh2;1e-200*y_col];
.tst.assert_approx["white_test tiny-e statistic";wh_tinye`statistic;wh_base`statistic;1e-8];
.tst.assert_approx["white_test tiny-e p_value";wh_tinye`p_value;wh_base`p_value;1e-8];
.tst.assert_equal["white_test rejects model without constant";.tst._throws_msg {.diag.white_test .lm.fit[flip (x_col;sin x_col);y_col]};"invalid_arg: white_test requires a constant in X"];
.tst.assert_equal["white_test rejects intercept-only model";.tst._throws_msg {.diag.white_test .lm.fit[enlist each N#1f;y_col]};"invalid_arg: white_test requires at least two columns including a constant"];
m_wh_nc:`X`residuals`n`p!(flip (4#1f;4#2f);1 -1 1 -1f;4;2);
.tst.assert_equal["white_test rejects all-constant predictors";.tst._throws_msg {.diag.white_test m_wh_nc};"invalid_arg: white_test requires at least one non-constant predictor"];
m_wh_df0:`X`residuals`n`p!(flip (4#1f;4#0f);1 -1 1 -1f;4;2);
.tst.assert_equal["white_test rejects zero-df auxiliary design";.tst._throws_msg {.diag.white_test m_wh_df0};"invalid_arg: white_test auxiliary design has zero model degrees of freedom"];
