/ test_nonparam_validation.q -- Signal-trap tests for Wave 5 nonparametric
/ test functions.

-1 "\n--- Nonparametric Tests Validation ---";

-1 "\n.htest.ks:";
.tst.assert_throws["ks empty x";{.htest.ks[`float$();1 2 3f]}];
.tst.assert_throws["ks empty y";{.htest.ks[1 2 3f;`float$()]}];

-1 "\n.htest.mannwhitney:";
.tst.assert_throws["mannwhitney empty x";{.htest.mannwhitney[`float$();1 2 3f]}];
.tst.assert_throws["mannwhitney empty y";{.htest.mannwhitney[1 2 3f;`float$()]}];

-1 "\n.htest.wilcoxon:";
.tst.assert_throws["wilcoxon length mismatch";{.htest.wilcoxon[1 2 3f;1 2f]}];
.tst.assert_throws["wilcoxon all zeros";{.htest.wilcoxon[1 2 3f;1 2 3f]}];

-1 "\n.htest.shapiro:";
.tst.assert_throws["shapiro n<4";{.htest.shapiro 1 2 3f}];

-1 "\n.htest.jarque_bera:";
.tst.assert_throws["jarque_bera n<4";{.htest.jarque_bera 1 2 3f}];

-1 "\n.htest nonparametric sanity checks:";

/ KS on identical samples: D=0, p=1
r1:.htest.ks[1 2 3 4 5f;1 2 3 4 5f];
.tst.assert_approx["ks identical samples D=0";r1`statistic;0f;1e-12];
.tst.assert_approx["ks identical samples p=1";r1`p_value;1f;1e-12];

/ Mann-Whitney on identical samples: U at mean, p ~ 1
r2:.htest.mannwhitney[1 2 3 4 5f;1 2 3 4 5f];
.tst.assert["mannwhitney identical samples returns dict";6=count r2];

/ Mann-Whitney with mixed numeric types (long x, float y) and cross-type ties
r_mw_mix:.htest.mannwhitney_alt[100 200 300;1 2 3f;`greater];
.tst.assert_approx["mannwhitney_alt mixed types statistic";r_mw_mix`statistic;9f;1e-12];
.tst.assert_approx["mannwhitney_alt mixed types p_value";r_mw_mix`p_value;0.04042774883157757;1e-12];
r_mw_tie:.htest.mannwhitney[1 2 3;2 4 6f];
r_mw_tie_f:.htest.mannwhitney[1 2 3f;2 4 6f];
.tst.assert_approx["mannwhitney mixed types with tie statistic";r_mw_tie`statistic;1.5;1e-12];
.tst.assert_approx["mannwhitney mixed types with tie p_value matches float";r_mw_tie`p_value;r_mw_tie_f`p_value;1e-12];

/ Mann-Whitney with scalar atom input
r_mw_atom:.htest.mannwhitney[5f;1 2 3f];
.tst.assert["mannwhitney scalar atom returns valid dict";(6=count r_mw_atom) and (r_mw_atom`statistic)=3f];
.tst.assert_equal["mannwhitney preserves exact 64-bit longs > 2^53";(.htest.mannwhitney[enlist 9007199254740993;enlist 9007199254740992])`statistic;1f];
.tst.assert_approx["mannwhitney large int64 diff no overflow";(.htest.mannwhitney[enlist 6000000000000000000;enlist -6000000000000000000])`ci;1.2e19 1.2e19;1e6];
.tst.assert_approx["hl_shift large int64 diff no overflow";.htest.hl_shift[enlist 6000000000000000000;enlist -6000000000000000000];1.2e19;1e6];
.tst.assert_equal["wilcoxon large int64 diff no overflow";(.htest.wilcoxon[enlist 6000000000000000000;enlist -6000000000000000000])`statistic;1f];
.tst.assert_approx["hl_pseudomedian 1e308 no Walsh overflow";.htest.hl_pseudomedian[enlist 1e308;enlist 0f];1e308;1e296];
.tst.assert_equal["wilcoxon scalar atoms succeed";(.htest.wilcoxon[5f;2f])`statistic;1f];
.tst.assert_equal["hl_pseudomedian scalar atoms succeed";.htest.hl_pseudomedian[5f;2f];3f];

/ Wilcoxon on identical paired samples raises (all zeros)
/ already covered above.

/ Jarque-Bera on perfectly symmetric data: JB ~ small
r3:.htest.jarque_bera (`float$1+til 100);
.tst.assert["jarque_bera symmetric data has small JB";(r3`statistic)<10f];

/ Shapiro-Wilk: just sanity-check the dict shape and W in (0, 1]
r4:.htest.shapiro `float$1+til 30;
.tst.assert["shapiro returns 6-key dict";6=count r4];
.tst.assert["shapiro W in (0, 1]";((r4`statistic)>0f) and (r4`statistic)<=1f];
