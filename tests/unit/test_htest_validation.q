/ test_htest_validation.q -- Input validation tests for .htest.* functions.
/ Tieout suite covers numeric correctness; these tests cover signal handling
/ for invalid arguments.

-1 "\n--- Parametric Tests Validation ---";

-1 "\n.htest.ttest1:";
.tst.assert_throws["ttest1 with n=1";{.htest.ttest1[enlist 5f;0f]}];

-1 "\n.htest.ttest2 / welch:";
.tst.assert_throws["ttest2 with empty x";{.htest.ttest2[`float$();1 2 3f]}];
.tst.assert_throws["ttest2 with n=1 group";{.htest.ttest2[enlist 1f;1 2 3f]}];
.tst.assert_throws["welch with n=1 group";{.htest.welch[1 2 3f;enlist 1f]}];

-1 "\n.htest.ttest_paired:";
.tst.assert_throws["ttest_paired length mismatch";{.htest.ttest_paired[1 2 3f;1 2f]}];

-1 "\n.htest.ftest:";
.tst.assert_throws["ftest with n=1 group";{.htest.ftest[enlist 1f;1 2 3f]}];

-1 "\n.htest.chisq_gof:";
.tst.assert_equal["chisq_gof length mismatch";.tst._throws_msg {.htest.chisq_gof[10 12 11f;10 10f]};"invalid_arg: observed and expected must have the same length"];
.tst.assert_equal["chisq_gof k=1";.tst._throws_msg {.htest.chisq_gof[enlist 10f;enlist 10f]};"invalid_arg: chisq_gof requires at least 2 categories"];
.tst.assert_equal["chisq_gof zero expected";.tst._throws_msg {.htest.chisq_gof[10 0f;10 0f]};"invalid_arg: expected counts must be finite and positive"];
.tst.assert_equal["chisq_gof zero expected nonzero obs";.tst._throws_msg {.htest.chisq_gof[10 1f;10 0f]};"invalid_arg: expected counts must be finite and positive"];
.tst.assert_equal["chisq_gof negative expected";.tst._throws_msg {.htest.chisq_gof[10 5f;16 -1f]};"invalid_arg: expected counts must be finite and positive"];
.tst.assert_equal["chisq_gof negative observed";.tst._throws_msg {.htest.chisq_gof[-1 11f;5 5f]};"invalid_arg: observed counts must be finite and non-negative"];
.tst.assert_equal["chisq_gof +0w expected";.tst._throws_msg {.htest.chisq_gof[10 20f;(10f;0w)]};"invalid_arg: expected counts must be finite and positive"];
.tst.assert_equal["chisq_gof +0w observed";.tst._throws_msg {.htest.chisq_gof[(10f;0w);10 20f]};"invalid_arg: observed counts must be finite and non-negative"];
.tst.assert_equal["chisq_gof 0n observed";.tst._throws_msg {.htest.chisq_gof[10 0n;10 10f]};"invalid_arg: observed counts must be finite and non-negative"];
.tst.assert_equal["chisq_gof 0n expected";.tst._throws_msg {.htest.chisq_gof[10 10f;10 0n]};"invalid_arg: expected counts must be finite and positive"];
.tst.assert_equal["chisq_gof 0W observed";.tst._throws_msg {.htest.chisq_gof[10 0W;10 10]};"invalid_arg: counts must be finite"];
.tst.assert_equal["chisq_gof -0W expected";.tst._throws_msg {.htest.chisq_gof[10 10;10 -0W]};"invalid_arg: counts must be finite"];
.tst.assert_equal["chisq_gof 0Wi expected";.tst._throws_msg {.htest.chisq_gof[10 10i;10 0Wi]};"invalid_arg: counts must be finite"];
.tst.assert_equal["chisq_gof 0Wh observed";.tst._throws_msg {.htest.chisq_gof[10 0Wh;10 10h]};"invalid_arg: counts must be finite"];
.tst.assert_equal["chisq_gof mixed 0h 0W observed";.tst._throws_msg {.htest.chisq_gof[(10f;0W);10 10f]};"invalid_arg: counts must be finite"];
.tst.assert_equal["chisq_gof mixed 0h 0Wi observed";.tst._throws_msg {.htest.chisq_gof[(10f;0Wi);10 10f]};"invalid_arg: counts must be finite"];
.tst.assert_equal["chisq_gof mixed 0h 0Wh observed";.tst._throws_msg {.htest.chisq_gof[(10f;0Wh);10 10f]};"invalid_arg: counts must be finite"];
.tst.assert_equal["chisq_gof mixed 0h finite";(.htest.chisq_gof[(10f;20);10 20f])`statistic;0f];
.tst.assert_equal["chisq_gof rejects non-numeric expected";.tst._throws_msg {.htest.chisq_gof[10 20f;"ab"]};"invalid_arg: observed and expected must be 1-D numeric vectors"];
.tst.assert_equal["chisq_gof 2-D input";.tst._throws_msg {.htest.chisq_gof[(10 10f;10 10f);(10 10f;10 10f)]};"invalid_arg: observed and expected must be 1-D numeric vectors"];
.tst.assert_equal["chisq_gof empty ()";.tst._throws_msg {.htest.chisq_gof[();()]};"invalid_arg: chisq_gof requires at least 2 categories"];
.tst.assert_equal["chisq_gof empty float[]";.tst._throws_msg {.htest.chisq_gof[`float$();`float$()]};"invalid_arg: chisq_gof requires at least 2 categories"];
.tst.assert_equal["chisq_gof rejects (::)";.tst._throws_msg {.htest.chisq_gof[(::);1 2f]};"invalid_arg: observed and expected must be 1-D numeric vectors"];
.tst.assert_equal["chisq_gof rejects lambda";.tst._throws_msg {.htest.chisq_gof[{x};1 2f]};"invalid_arg: observed and expected must be 1-D numeric vectors"];
gof_big:.htest.chisq_gof[2e160 1e160f;1.5e160 1.5e160f];
.tst.assert_approx["chisq_gof large-scale avoids xexp 2 overflow";(abs gof_big[`statistic]-3.333333333333333e159)%3.333333333333333e159;0f;1e-12];
.tst.assert_equal["chisq_gof zero observed total";.tst._throws_msg {.htest.chisq_gof[0 0f;10 10f]};"invalid_arg: observed and expected totals must agree within 1e-8 relative tolerance"];
.tst.assert_equal["chisq_gof mismatched totals";.tst._throws_msg {.htest.chisq_gof[10 10f;20 20f]};"invalid_arg: observed and expected totals must agree within 1e-8 relative tolerance"];
.tst.assert_equal["chisq_gof totals differ by 2e-8";.tst._throws_msg {.htest.chisq_gof[50000000 50000002f;50000000 50000000f]};"invalid_arg: observed and expected totals must agree within 1e-8 relative tolerance"];
.tst.assert_approx["chisq_gof totals agree within 1e-8";(.htest.chisq_gof[500000000 500000005f;500000000 500000000f])`statistic;5e-8;1e-10];

-1 "\n.htest.chisq_ind:";
.tst.assert_equal["chisq_ind too small (1xN)";.tst._throws_msg {.htest.chisq_ind enlist 10 15 20f};"invalid_arg: chisq_ind requires at least a 2x2 table"];
.tst.assert_equal["chisq_ind too small (Nx1)";.tst._throws_msg {.htest.chisq_ind (enlist 10f;enlist 20f)};"invalid_arg: chisq_ind requires a rectangular 2-D numeric matrix of at least 2x2"];
.tst.assert_equal["chisq_ind ragged table";.tst._throws_msg {.htest.chisq_ind (10 20f;30 40 50f)};"invalid_arg: chisq_ind requires a rectangular 2-D numeric matrix of at least 2x2"];
.tst.assert_equal["chisq_ind 1-D vector";.tst._throws_msg {.htest.chisq_ind 10 20 30f};"invalid_arg: chisq_ind requires at least a 2x2 table"];
.tst.assert_equal["chisq_ind zero row total";.tst._throws_msg {.htest.chisq_ind (10 20f;0 0f)};"invalid_arg: row and column totals must be positive"];
.tst.assert_equal["chisq_ind zero col total";.tst._throws_msg {.htest.chisq_ind (10 0f;20 0f)};"invalid_arg: row and column totals must be positive"];
.tst.assert_equal["chisq_ind all-zero table";.tst._throws_msg {.htest.chisq_ind (0 0f;0 0f)};"invalid_arg: row and column totals must be positive"];
.tst.assert_equal["chisq_ind negative entry";.tst._throws_msg {.htest.chisq_ind (10 -1f;20 5f)};"invalid_arg: contingency table entries must be finite and non-negative"];
.tst.assert_equal["chisq_ind +0w entry";.tst._throws_msg {.htest.chisq_ind ((0w;1f);(1f;0f))};"invalid_arg: contingency table entries must be finite and non-negative"];
.tst.assert_equal["chisq_ind 0n entry";.tst._throws_msg {.htest.chisq_ind ((0n;10f);(5f;20f))};"invalid_arg: contingency table entries must be finite and non-negative"];
.tst.assert_equal["chisq_ind 0W entry";.tst._throws_msg {.htest.chisq_ind ((0W;1);(1;2))};"invalid_arg: contingency table entries must be finite"];
.tst.assert_equal["chisq_ind 0Wi entry";.tst._throws_msg {.htest.chisq_ind ((0Wi;1i);(1i;2i))};"invalid_arg: contingency table entries must be finite"];
.tst.assert_equal["chisq_ind 0Wh entry";.tst._throws_msg {.htest.chisq_ind ((0Wh;1h);(1h;2h))};"invalid_arg: contingency table entries must be finite"];
.tst.assert_equal["chisq_ind total overflow";.tst._throws_msg {.htest.chisq_ind ((1e308;1e308);(1e308;1e308))};"invalid_arg: contingency table total must be finite"];
.tst.assert_equal["chisq_ind rejects (::) row";.tst._throws_msg {.htest.chisq_ind ((::);1 2f)};"invalid_arg: chisq_ind requires a rectangular 2-D numeric matrix of at least 2x2"];
.tst.assert_equal["chisq_ind rejects lambda row";.tst._throws_msg {.htest.chisq_ind ({x};1 2f)};"invalid_arg: chisq_ind requires a rectangular 2-D numeric matrix of at least 2x2"];
.tst.assert_equal["chisq_ind extreme-scale expected underflow";.tst._throws_msg {.htest.chisq_ind ((1e200;0f;0f);(0f;1e200;0f);(0f;0f;1e-200))};"invalid_arg: expected cell counts underflowed to zero"];
ci_huge:.htest.chisq_ind ((2e160;1e160);(1e160;2e160));
.tst.assert_approx["chisq_ind large-scale avoids xexp 2 overflow";(abs ci_huge[`statistic]-6.666666666666667e159)%6.666666666666667e159;0f;1e-12];
ci_big:.htest.chisq_ind (3000000000 1000000000;1000000000 3000000000);
.tst.assert_approx["chisq_ind large int avoids 64-bit overflow";(abs ci_big[`statistic]-1999999998.0000002)%1999999998.0000002;0f;1e-12];
.tst.assert_equal["chisq_ind large int p_value = 0";ci_big`p_value;0f];
ci_yates0:.htest.chisq_ind (10 10f;10 10f);
.tst.assert_equal["chisq_ind 2x2 Yates clamp stat=0";ci_yates0`statistic;0f];
.tst.assert_equal["chisq_ind 2x2 Yates clamp p=1";ci_yates0`p_value;1f];
ci_ti:.htest.chisq_ind ((1e200;1e200);(1e-130;1e-130));
ci_ti_t:.htest.chisq_ind flip ((1e200;1e200);(1e-130;1e-130));
.tst.assert_equal["chisq_ind transpose-invariant stat";ci_ti`statistic;ci_ti_t`statistic];
.tst.assert_equal["chisq_ind transpose-invariant p";ci_ti`p_value;ci_ti_t`p_value];
/ Pin scipy.stats.chi2_contingency float64 parity on (3 3)#1e60 (P3-12)
ci_u60:.htest.chisq_ind (3 3)#1e60;
.tst.assert_approx["chisq_ind (3 3)#1e60 scipy parity stat";(ci_u60`statistic)%2.8645818417203707e29;1f;1e-12];
.tst.assert_equal["chisq_ind (3 3)#1e60 scipy parity p";ci_u60`p_value;0f];
sh_tail:.htest.shapiro (99#0f),1f;
.tst.assert_approx["shapiro extreme upper-tail p-value rel_err";(sh_tail`p_value)%3.37114230778e-22;1f;1e-6];

-1 "\n.htest.anova1:";
.tst.assert_throws["anova1 length mismatch";{.htest.anova1[1 2 3 4f;1 2 3]}];
.tst.assert_throws["anova1 only 1 group";{.htest.anova1[1 2 3f;1 1 1]}];

-1 "\n.htest.cortest:";
.tst.assert_throws["cortest length mismatch";{.htest.cortest[1 2 3f;1 2f]}];
.tst.assert_throws["cortest n<=2";{.htest.cortest[1 2f;3 4f]}];

-1 "\n.htest.proptest:";
.tst.assert_throws["proptest p0<=0";{.htest.proptest[10;100;0f]}];
.tst.assert_throws["proptest p0>=1";{.htest.proptest[10;100;1f]}];
.tst.assert_throws["proptest n=0";{.htest.proptest[10;0;0.5]}];
.tst.assert_throws["proptest x>n";{.htest.proptest[150;100;0.5]}];
.tst.assert_throws["proptest x<0";{.htest.proptest[-1;100;0.5]}];

-1 "\n.htest sanity checks (golden small examples):";

/ One-sample t-test against mean of x: stat ~ 0 and p ~ 1
r1:.htest.ttest1[1 2 3 4 5f;3f];
.tst.assert_approx["ttest1 stat at mean";r1`statistic;0f;1e-12];
.tst.assert_approx["ttest1 p at mean";r1`p_value;1f;1e-12];

/ Two-sample t-test result has the standard 6-key dictionary.
r2:.htest.ttest2[1 2 3 4 5f;2 3 4 5 6f];
.tst.assert["ttest2 returns standard 6-key dict";6=count[r2]];
.tst.assert_equal["ttest2 result keys";key r2;`statistic`df`p_value`method`alternative`ci];

/ Perfect correlation -> p-value ~ 0
r3:.htest.cortest[1 2 3 4 5f;2 4 6 8 10f];
.tst.assert["cortest perfect correlation -> p<1e-10";r3[`p_value]<1e-10];

/ Equal proportions -> z = 0, p = 1
r4:.htest.proptest[50;100;0.5];
.tst.assert_approx["proptest at p0 stat=0";r4`statistic;0f;1e-12];
.tst.assert_approx["proptest at p0 p=1";r4`p_value;1f;1e-12];
