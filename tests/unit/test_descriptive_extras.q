/ test_descriptive_extras.q -- Unit tests for descriptive functions with
/ dict/table outputs (summary, freq, crosstab) plus input-validation checks
/ for the rest. Tieout suite covers numeric correctness; these tests cover
/ structure, edge cases, and signaled errors.

-1 "\n--- Descriptive Statistics: Extras & Validation ---";

/ -----------------------------------------------------------------------------
/ summary -- returns 8-number dictionary
/ -----------------------------------------------------------------------------
-1 "\n.desc.summary:";

s:.desc.summary 1 2 3 4 5f;
.tst.assert_equal["summary keys";key s;`n`mean`sd`min`q25`median`q75`max];
.tst.assert_equal["summary n";s`n;5];
.tst.assert_approx["summary mean";s`mean;3f;1e-12];
.tst.assert_approx["summary sd";s`sd;sqrt 2.5;1e-12];
.tst.assert_approx["summary min";s`min;1f;1e-12];
.tst.assert_approx["summary q25";s`q25;2f;1e-12];
.tst.assert_approx["summary median";s`median;3f;1e-12];
.tst.assert_approx["summary q75";s`q75;4f;1e-12];
.tst.assert_approx["summary max";s`max;5f;1e-12];

/ -----------------------------------------------------------------------------
/ freq -- returns table {val, cnt, prop}
/ -----------------------------------------------------------------------------
-1 "\n.desc.freq:";

f:.desc.freq 1 1 2 2 2 3f;
.tst.assert_equal["freq columns";cols f;`val`cnt`prop];
.tst.assert_equal["freq vals";f`val;1 2 3f];
.tst.assert_equal["freq cnts";f`cnt;2 3 1];
.tst.assert_approx["freq props";f`prop;(2 3 1)%6f;1e-12];
.tst.assert["freq props sum to 1";1f=sum f`prop];

f2:.desc.freq `a`b`a`c`a`b;
.tst.assert_equal["freq symbol vals";f2`val;`a`b`c];
.tst.assert_equal["freq symbol cnts";f2`cnt;3 2 1];

/ -----------------------------------------------------------------------------
/ crosstab -- contingency table as a matrix
/ -----------------------------------------------------------------------------
-1 "\n.desc.crosstab:";

xx:1 1 2 2 3 3;
yy:`a`b`a`b`a`b;
ct:.desc.crosstab[xx;yy];
.tst.assert_equal["crosstab shape (3x2)";(count ct;count ct 0);3 2];
.tst.assert_equal["crosstab values (each cell = 1)";ct;(3 2)#1 1 1 1 1 1];

xx2:1 1 1 2 2 3;
yy2:`a`a`b`a`b`b;
ct2:.desc.crosstab[xx2;yy2];
/ Row 1 (x=1): a=2, b=1. Row 2 (x=2): a=1, b=1. Row 3 (x=3): a=0, b=1.
.tst.assert_equal["crosstab uneven";ct2;(3 2)#2 1 1 1 0 1];

/ -----------------------------------------------------------------------------
/ Validation -- assert invalid arguments signal
/ -----------------------------------------------------------------------------
-1 "\n.desc validation:";

.tst.assert_throws["var with n=1";{.desc.var enlist 3f}];
.tst.assert_throws["sd with n=1";{.desc.sd enlist 3f}];
.tst.assert_throws["skewness with n=2";{.desc.skewness 1 2f}];
.tst.assert_throws["kurtosis with n=3";{.desc.kurtosis 1 2 3f}];
.tst.assert_throws["quantile p<0";{.desc.quantile_scalar[1 2 3f;-0.1]}];
.tst.assert_throws["quantile p>1";{.desc.quantile_scalar[1 2 3f;1.1]}];
.tst.assert_throws["quantile empty";{.desc.quantile_scalar[`float$();0.5]}];
.tst.assert_equal["trimmed_mean trim>=0.5";.tst._throws_msg {.desc.trimmed_mean[1 2 3 4f;0.5]};"invalid_arg: trim fraction must be in [0, 0.5)"];
.tst.assert_equal["trimmed_mean trim<0";.tst._throws_msg {.desc.trimmed_mean[1 2 3 4f;-0.1]};"invalid_arg: trim fraction must be in [0, 0.5)"];
.tst.assert_equal["trimmed_mean vector tr";.tst._throws_msg {.desc.trimmed_mean[1 2 3 4f;0.1 0.2f]};"invalid_arg: trim fraction must be in [0, 0.5)"];
.tst.assert_equal["trimmed_mean null tr";.tst._throws_msg {.desc.trimmed_mean[1 2 3 4f;0n]};"invalid_arg: trim fraction must be in [0, 0.5)"];
.tst.assert_equal["trimmed_mean boolean tr";.tst._throws_msg {.desc.trimmed_mean[1 2 3 4f;0b]};"invalid_arg: trim fraction must be in [0, 0.5)"];
.tst.assert_approx["trimmed_mean integer scalar tr=0";.desc.trimmed_mean[1 2 3 4f;0];2.5;1e-12];
.tst.assert_approx["trimmed_mean tr=0.5-4e-15";.desc.trimmed_mean[1 2 3 4f;0.5-4e-15];2.5;1e-12];
.tst.assert_equal["trimmed_mean empty float[]";.tst._throws_msg {.desc.trimmed_mean[`float$();0.1]};"invalid_arg: x must be non-empty"];
.tst.assert_equal["trimmed_mean empty long[]";.tst._throws_msg {.desc.trimmed_mean[`long$();0.1]};"invalid_arg: x must be non-empty"];
.tst.assert_equal["trimmed_mean empty general list";.tst._throws_msg {.desc.trimmed_mean[();0f]};"invalid_arg: x must be non-empty"];
.tst.assert_equal["trimmed_mean non-numeric string";.tst._throws_msg {.desc.trimmed_mean["abc";0.1]};"invalid_arg: x must be numeric"];
.tst.assert_equal["trimmed_mean non-numeric symbol";.tst._throws_msg {.desc.trimmed_mean[`a;0.1]};"invalid_arg: x must be numeric"];
.tst.assert_equal["trimmed_mean rejects (::)";.tst._throws_msg {.desc.trimmed_mean[(::);0.1]};"invalid_arg: x must be numeric"];
.tst.assert_equal["trimmed_mean rejects lambda";.tst._throws_msg {.desc.trimmed_mean[{x};0.1]};"invalid_arg: x must be numeric"];
.tst.assert_equal["trimmed_mean rejects non-numeric 0h list";.tst._throws_msg {.desc.trimmed_mean[(1f;`a);0.1]};"invalid_arg: x must be numeric"];
.tst.assert_equal["trimmed_mean propagates 0n with tr=0.2";.desc.trimmed_mean[1 2 0n 4 100f;0.2];0n];
.tst.assert_equal["trimmed_mean propagates 0N with tr=0.2";.desc.trimmed_mean[1 2 0N 4 100;0.2];0n];
.tst.assert_equal["trimmed_mean propagates scalar 0n with tr=0";.desc.trimmed_mean[0n;0f];0n];
.tst.assert_equal["trimmed_mean scalar float x";.desc.trimmed_mean[5f;0.1];5f];
.tst.assert_equal["trimmed_mean scalar long x";.desc.trimmed_mean[5;0.1];5f];
.tst.assert_equal["trimmed_mean enlist 5f";.desc.trimmed_mean[enlist 5f;0.2];5f];
.tst.assert_approx["trimmed_mean mixed numeric list";.desc.trimmed_mean[(1;2f;3;4f;100);0.2];3f;1e-12];
.tst.assert_equal["trimmed_mean mixed 0h +0W trims infinity";.desc.trimmed_mean[(1;1e20f;0W);0.34];1e20f];
.tst.assert_equal["trimmed_mean long 0W untrimmed -> 0w";.desc.trimmed_mean[1 2 0W;0f];0w];
.tst.assert_equal["trimmed_mean long -0W untrimmed -> -0w";.desc.trimmed_mean[1 2 -0W;0f];-0w];
.tst.assert_equal["trimmed_mean int 0Wi untrimmed -> 0w";.desc.trimmed_mean[1 2 0Wi;0f];0w];
.tst.assert_equal["trimmed_mean short 0Wh untrimmed -> 0w";.desc.trimmed_mean[1 2 0Wh;0f];0w];
.tst.assert_equal["trimmed_mean mixed 0h +-0Wi trims infinities";.desc.trimmed_mean[(1f;-0Wi;0Wi);0.34];1f];
.tst.assert_equal["trimmed_mean mixed 0h +-0Wh trims infinities";.desc.trimmed_mean[(1f;-0Wh;0Wh);0.34];1f];
.tst.assert_approx["trimmed_mean avoids sum overflow at 1e308";(.desc.trimmed_mean[0 1e308 1e308 1.1e308;0.25])%1e308;1f;1e-15];
.tst.assert_equal["trimmed_mean avoids overflow on symmetric +-1e308";.desc.trimmed_mean[-1e308 -1e308 1e308 1e308;0f];0f];
.tst.assert_throws["cv with mean=0";{.desc.cv -1 0 1f}];
.tst.assert_throws["cov length mismatch";{.desc.cov[1 2 3f;1 2f]}];
.tst.assert_throws["cor length mismatch";{.desc.cor[1 2 3f;1 2f]}];
.tst.assert_throws["spearman length mismatch";{.desc.spearman[1 2 3f;1 2f]}];
.tst.assert_throws["kendall length mismatch";{.desc.kendall[1 2 3f;1 2f]}];
.tst.assert_throws["cov_matrix n=1 row";{.desc.cov_matrix enlist 1 2 3f}];

/ -----------------------------------------------------------------------------
/ _ranks & spearman edge cases (null propagation, empty, constant, ints)
/ -----------------------------------------------------------------------------
-1 "\n.desc._ranks and .desc.spearman edge cases:";

.tst.assert_equal["_ranks propagates null";.desc._ranks 100 0n 200f;0n 0n 0n];
.tst.assert_equal["_ranks empty float[]";.desc._ranks `float$();`float$()];
.tst.assert_equal["spearman propagates null in x";.desc.spearman[100 0n 200f;10 20 30f];0n];
.tst.assert_equal["spearman propagates null in y";.desc.spearman[10 20 30f;100 0n 200f];0n];
.tst.assert_equal["spearman propagates null in both";.desc.spearman[100 0n 200f;10 0n 30f];0n];
.tst.assert_equal["spearman empty float[] returns 0n";.desc.spearman[`float$();`float$()];0n];
.tst.assert_equal["spearman n=1 returns 0n";.desc.spearman[enlist 1f;enlist 2f];0n];
.tst.assert_equal["spearman scalar atoms return 0n";.desc.spearman[1f;2f];0n];
.tst.assert_equal["spearman constant vector returns 0n";.desc.spearman[2 2 2 2f;1 2 3 4f];0n];
.tst.assert_approx["spearman integer inputs with ties";.desc.spearman[1 2 2 3;1 2 3 4];0.9486832980505139;1e-12];
.tst.assert_approx["spearman mixed numeric types";.desc.spearman[(100;1f;2f);100 1 2f];1f;1e-12];
.tst.assert_equal["_ranks mixed numeric types with cross-type tie";.desc._ranks (100;2;2f);3 1.5 1.5f];
.tst.assert_equal["_ranks preserves exact 64-bit longs > 2^53";.desc._ranks 9007199254740992 9007199254740993 9007199254740994;1 2 3f];
.tst.assert_approx["spearman preserves exact 64-bit longs > 2^53";.desc.spearman[9007199254740992 9007199254740993 9007199254740994;1 2 3];1f;1e-12];
.tst.assert_throws["spearman rejects char string";{.desc.spearman["abc";1 2 3]}];
.tst.assert_equal["spearman rejects non-numeric y";.tst._throws_msg {.desc.spearman[1 2 3f;"abc"]};"invalid_arg: x and y must be 1-D numeric vectors"];
.tst.assert_throws["spearman rejects 2-D matrix";{.desc.spearman[(1 2f;3 4f);(5 6f;7 8f)]}];
mw_null3:.htest.mannwhitney[1 0n 3f;2 4 6f];
.tst.assert["mannwhitney propagates null statistic, p_value, ci (n=3)";(null mw_null3`statistic) and (null mw_null3`p_value) and (mw_null3`ci)~0n 0n];
mw_null10:.htest.mannwhitney[10 20 30 0n 50 60 70 80 90 100f;1 2 3 4 5 6 7 8 9 10f];
.tst.assert["mannwhitney propagates null statistic, p_value, ci (n=10)";(null mw_null10`statistic) and (null mw_null10`p_value) and (mw_null10`ci)~0n 0n];
mw_null_lt:.htest.mannwhitney_alt[1 0n 3f;2 4 6f;`less];
.tst.assert["mannwhitney_alt less propagates null statistic, p_value, ci";(null mw_null_lt`statistic) and (null mw_null_lt`p_value) and (mw_null_lt`ci)~0n 0n];
wcx_null:.htest.wilcoxon[1 0n 3 4 5 6 7 8f;8#0f];
.tst.assert["wilcoxon propagates null statistic, p_value, ci";(null wcx_null`statistic) and (null wcx_null`p_value) and (wcx_null`ci)~0n 0n];
wcx_null_gt:.htest.wilcoxon_alt[1 0n 3 4 5 6 7 8f;8#0f;`greater];
.tst.assert["wilcoxon_alt greater propagates null statistic, p_value, ci";(null wcx_null_gt`statistic) and (null wcx_null_gt`p_value) and (wcx_null_gt`ci)~0n 0n];
.tst.assert["wilcoxon _wsr propagates null W+";null first .htest._wsr 1 0n 3f];
.tst.assert_equal["hl_shift propagates null in x";.htest.hl_shift[1 0n 3f;2 4 6f];0n];
.tst.assert_equal["hl_shift propagates null in y";.htest.hl_shift[1 2 3f;2 0n 6f];0n];
.tst.assert_equal["hl_pseudomedian propagates null in x";.htest.hl_pseudomedian[1 0n 3f;0 0 0f];0n];
.tst.assert_equal["hl_pseudomedian propagates null in y";.htest.hl_pseudomedian[1 2 3f;0 0n 0f];0n];
