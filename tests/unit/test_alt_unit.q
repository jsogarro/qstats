/ test_alt_unit.q -- Unit and property tests for one-sided alternatives.
/ (b) swap property, (c) invalid `alt` signals, (d) existing validation still
/ fires through each <name>_alt.

-1 "\n--- One-sided Alternatives Unit Tests ---";

/ .tst.assert_throws passes on any signal; this matches the signal text against a like-pattern, so an
/ undefined name or 'type cannot pass for 'invalid_arg.
.tst.assert_signal:{[nm;f;pfx]
  r:@[{x[];""};f;{x}];
  ok:r like pfx;
  .tst.assert[nm;ok];
  if[not ok; -1 "    trapped: \"",r,"\""];
 };

/ thunk: fully-applied-but-one projection, so assert_signal can call it with [].
.tst.thunk:{[f;a;u] f a};

tx:1 2 3 5 8 9f;
ty:2 4 5 9 11 14 15f;

/ (c) invalid alt on every sibling. `$"two-sided", `up and a string.
-1 "\nalternative validation:";
alt_calls:(
  ("ttest1_alt";{[a] .htest.ttest1_alt[tx;1f;a]});
  ("ttest2_alt";{[a] .htest.ttest2_alt[tx;ty;a]});
  ("welch_alt";{[a] .htest.welch_alt[tx;ty;a]});
  ("ttest_paired_alt";{[a] .htest.ttest_paired_alt[tx;1f+tx*tx;a]});
  ("ftest_alt";{[a] .htest.ftest_alt[tx;ty;a]});
  ("cortest_alt";{[a] .htest.cortest_alt[tx;1f+tx*tx;a]});
  ("proptest_alt";{[a] .htest.proptest_alt[60;100;0.5;a]});
  ("mannwhitney_alt";{[a] .htest.mannwhitney_alt[tx;ty;a]});
  ("wilcoxon_alt";{[a] .htest.wilcoxon_alt[tx;1f+tx*tx;a]});
  ("ks_alt";{[a] .htest.ks_alt[tx;ty;a]}));
bad_alts:(`$"two-sided";`up;"less");
{[call]
  {[nm;f;a]
    .tst.assert_signal[nm," alt=",-3!a;.tst.thunk[f;a;];"invalid_arg: alternative*"]
   }[call 0;call 1] each bad_alts
 } each alt_calls;

/ (d) the originals' validation errors are unchanged when reached via _alt.
-1 "\nexisting validation through _alt:";
.tst.assert_signal["ttest1_alt n<2";{.htest.ttest1_alt[enlist 5f;0f;`less]};"invalid_arg: ttest1 requires*"];
.tst.assert_signal["ttest2_alt n<2";{.htest.ttest2_alt[enlist 5f;ty;`less]};"invalid_arg: ttest2 requires*"];
.tst.assert_signal["welch_alt n<2";{.htest.welch_alt[tx;enlist 5f;`greater]};"invalid_arg: welch requires*"];
.tst.assert_signal["ttest_paired_alt length";{.htest.ttest_paired_alt[tx;ty;`less]};"invalid_arg: x and y must have the same length"];
.tst.assert_signal["ftest_alt n<2";{.htest.ftest_alt[tx;enlist 5f;`greater]};"invalid_arg: ftest requires*"];
.tst.assert_signal["cortest_alt length";{.htest.cortest_alt[tx;ty;`less]};"invalid_arg: x and y must have the same length"];
.tst.assert_signal["cortest_alt n<3";{.htest.cortest_alt[1 2f;3 4f;`less]};"invalid_arg: cortest requires*"];
.tst.assert_signal["proptest_alt p0";{.htest.proptest_alt[5;10;1.5;`less]};"invalid_arg: p0 must be*"];
.tst.assert_signal["proptest_alt successes";{.htest.proptest_alt[11;10;0.5;`greater]};"invalid_arg: successes must be*"];
.tst.assert_signal["mannwhitney_alt empty";{.htest.mannwhitney_alt[();ty;`less]};"invalid_arg: both samples must be non-empty"];
.tst.assert_signal["wilcoxon_alt length";{.htest.wilcoxon_alt[tx;ty;`less]};"invalid_arg: x and y must have the same length"];
.tst.assert_signal["wilcoxon_alt all zero";{.htest.wilcoxon_alt[tx;tx;`greater]};"invalid_arg: all paired differences are zero"];
.tst.assert_signal["ks_alt empty";{.htest.ks_alt[tx;();`greater]};"invalid_arg: both samples must be non-empty"];

/ (b) swap property: reversing the samples swaps the directions. Run last in
/ this section so the signal checks above are reported even before the
/ implementation exists.
-1 "\nswap property:";
sw_tol:1e-12;
.tst.assert_approx["ttest2 p_greater[x;y]=p_less[y;x]";(.htest.ttest2_alt[tx;ty;`greater])`p_value;(.htest.ttest2_alt[ty;tx;`less])`p_value;sw_tol];
.tst.assert_approx["ttest2 p_less[x;y]=p_greater[y;x]";(.htest.ttest2_alt[tx;ty;`less])`p_value;(.htest.ttest2_alt[ty;tx;`greater])`p_value;sw_tol];
.tst.assert_approx["welch p_greater[x;y]=p_less[y;x]";(.htest.welch_alt[tx;ty;`greater])`p_value;(.htest.welch_alt[ty;tx;`less])`p_value;sw_tol];
.tst.assert_approx["welch p_less[x;y]=p_greater[y;x]";(.htest.welch_alt[tx;ty;`less])`p_value;(.htest.welch_alt[ty;tx;`greater])`p_value;sw_tol];
.tst.assert_approx["ftest p_greater[x;y]=p_less[y;x]";(.htest.ftest_alt[tx;ty;`greater])`p_value;(.htest.ftest_alt[ty;tx;`less])`p_value;sw_tol];
.tst.assert_approx["ftest p_less[x;y]=p_greater[y;x]";(.htest.ftest_alt[tx;ty;`less])`p_value;(.htest.ftest_alt[ty;tx;`greater])`p_value;sw_tol];
.tst.assert_approx["mannwhitney p_greater[x;y]=p_less[y;x]";(.htest.mannwhitney_alt[tx;ty;`greater])`p_value;(.htest.mannwhitney_alt[ty;tx;`less])`p_value;sw_tol];
.tst.assert_approx["mannwhitney p_less[x;y]=p_greater[y;x]";(.htest.mannwhitney_alt[tx;ty;`less])`p_value;(.htest.mannwhitney_alt[ty;tx;`greater])`p_value;sw_tol];
.tst.assert_approx["ks p_greater[x;y]=p_less[y;x]";(.htest.ks_alt[tx;ty;`greater])`p_value;(.htest.ks_alt[ty;tx;`less])`p_value;sw_tol];
.tst.assert_approx["ks p_less[x;y]=p_greater[y;x]";(.htest.ks_alt[tx;ty;`less])`p_value;(.htest.ks_alt[ty;tx;`greater])`p_value;sw_tol];

/ Sign anchors: the swap property cannot see a direction swap applied to both
/ argument orders, so check one case where H1 "greater" clearly holds.
-1 "\nsign anchors:";
.tst.sign_anchor:{[nm;f]
  .tst.assert[nm," p(greater)<0.05";((f`greater)`p_value)<0.05];
  .tst.assert[nm," p(less)>0.5";((f`less)`p_value)>0.5];
 };
ah:10 11 12 13 14 15f;
al:1 3 2 4 4 5f;
aw:1 5 10 15 20 25f;
.tst.sign_anchor["ttest1";{[a] .htest.ttest1_alt[ah;0f;a]}];
.tst.sign_anchor["ttest2";{[a] .htest.ttest2_alt[ah;al;a]}];
.tst.sign_anchor["welch";{[a] .htest.welch_alt[ah;al;a]}];
.tst.sign_anchor["ttest_paired";{[a] .htest.ttest_paired_alt[ah;al;a]}];
.tst.sign_anchor["ftest";{[a] .htest.ftest_alt[aw;ah;a]}];
.tst.sign_anchor["cortest";{[a] .htest.cortest_alt[ah;ah+al;a]}];
.tst.sign_anchor["proptest";{[a] .htest.proptest_alt[80;100;0.5;a]}];
.tst.sign_anchor["mannwhitney";{[a] .htest.mannwhitney_alt[ah;al;a]}];
.tst.sign_anchor["wilcoxon";{[a] .htest.wilcoxon_alt[ah;al;a]}];
/ ks: greater means the ECDF of x lies above that of y, i.e. x tends to be smaller.
.tst.sign_anchor["ks";{[a] .htest.ks_alt[al;ah;a]}];

/ Hodges-Lehmann estimates and the CI size cap.
-1 "\nHodges-Lehmann:";
.tst.assert_approx["hl_shift[x+3.5;y] = 3.5 + hl_shift[x;y]";.htest.hl_shift[tx+3.5;ty];3.5+.htest.hl_shift[tx;ty];1e-12];
.tst.assert_signal["hl_shift empty";{.htest.hl_shift[();ty]};"invalid_arg: both samples must be non-empty"];
/ 3163*3163 > 1e7 pairs: no CI, and nothing of that size is allocated.
orig_s_alt:system "S";
system "S 2026";
hl_big:3163?1f;
.tst.assert_equal["mannwhitney ci above 1e7 pairs";(.htest.mannwhitney_alt[hl_big;hl_big;`less])`ci;0n 0n];
.tst.assert["mannwhitney above the cap avoids O(n^2) allocation";5000000>last system "ts .htest.mannwhitney_alt[hl_big;hl_big;`two.sided]"];
.tst.assert_approx["hl_pseudomedian[x;y] = neg hl_pseudomedian[y;x]";.htest.hl_pseudomedian[tx;1f+tx*tx];neg .htest.hl_pseudomedian[1f+tx*tx;tx];1e-12];
/ all differences equal: every Walsh average is 1 (R reports the midrange, 1)
.tst.assert_equal["hl_pseudomedian constant differences";.htest.hl_pseudomedian[2 2 2f;1 1 1f];1f];
.tst.assert_signal["hl_pseudomedian length";{.htest.hl_pseudomedian[tx;ty]};"invalid_arg: x and y must have the same length"];
.tst.assert_signal["hl_pseudomedian all zero";{.htest.hl_pseudomedian[tx;tx]};"invalid_arg: all paired differences are zero"];
/ n=4473 gives 4473*4474/2 > 1e7 Walsh averages: no CI, nothing of that size allocated.
hl_bigp:4473?1f;
.tst.assert_equal["wilcoxon ci above 1e7 Walsh averages";(.htest.wilcoxon_alt[hl_bigp;0f*hl_bigp;`greater])`ci;0n 0n];
.tst.assert["wilcoxon above the cap avoids O(n^2) allocation";5000000>last system "ts .htest.wilcoxon_alt[hl_bigp;0f*hl_bigp;`two.sided]"];
system "S ",string orig_s_alt;
/ zero differences are dropped first, as R does: d = 1 2 gives 1.5 (R: 1.5)
.tst.assert_approx["hl_pseudomedian drops zero differences";.htest.hl_pseudomedian[1 2 0 0f;0 0 0 0f];1.5;1e-12];

/ durbin_watson_alt: alt validation, the existing n = p + 1 check, delegate.
-1 "\ndurbin_watson_alt:";
dw_m:.lm.fit[(8#1f),'1 2 3 4 5 6 7 8f;1 3 2 5 4 6 8 7f];
.tst.assert_signal["durbin_watson_alt `two-sided";{.diag.durbin_watson_alt[dw_m;`$"two-sided"]};"invalid_arg: alternative must be one of*"];
.tst.assert_signal["durbin_watson_alt `up";{.diag.durbin_watson_alt[dw_m;`up]};"invalid_arg: alternative must be one of*"];
.tst.assert_signal["durbin_watson_alt string";{.diag.durbin_watson_alt[dw_m;"less"]};"invalid_arg: alternative must be one of*"];
.tst.assert_signal["durbin_watson_alt n = p + 1";{.diag.durbin_watson_alt[.lm.fit[(1 1f;1 2f;1 4f);1 2.5 2f];`less]};"invalid_arg: durbin_watson needs n > p + 1"];
.tst.assert_equal["durbin_watson = durbin_watson_alt greater";.diag.durbin_watson dw_m;.diag.durbin_watson_alt[dw_m;`greater]];
/ long inputs still give a float CI, as every other .htest result does
.tst.assert_equal["mannwhitney ci is float for long inputs (two.sided)";type (.htest.mannwhitney_alt[1 2 3 7;4 5 6 9;`two.sided])`ci;9h];
.tst.assert_equal["mannwhitney ci is float for long inputs (greater)";type (.htest.mannwhitney_alt[1 2 3 7;4 5 6 9;`greater])`ci;9h];
