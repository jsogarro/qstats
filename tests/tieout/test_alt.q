/ test_alt.q -- Tie-out tests for one-sided alternatives (<name>_alt siblings).
/ Reference cases live under the <name>_alt keys of the reference JSON files.
/ Each case carries "alt" ("less" | "greater"), the inputs, and the expected
/ statistic, p_value and the finite CI bound (ci_lo for greater, ci_hi for
/ less). The other bound is a cap that JSON cannot carry, asserted exactly.

-1 "\n--- One-sided Alternatives Tie-Out ---";

refh:.j.k raze read0 `:tests/reference/htest.json;

/ caps is (cap of ci_lo when alt=less; cap of ci_hi when alt=greater).
.tst.run_alt_cases:{[name;cases;fn;stol;ptol;caps]
  i:0;
  while[i<count cases;
    c:cases i;
    nm:name,"[",string[i],"/",(c`alt),"] ";
    res:fn c;
    .tst.assert_approx[nm,"statistic";`float$res`statistic;`float$c`statistic;stol];
    .tst.assert_approx[nm,"p_value";res`p_value;c`p_value;ptol];
    .tst.assert_equal[nm,"alternative";res`alternative;c`alt];
    if[`df in key c; .tst.assert_approx[nm,"df";`float$res`df;`float$c`df;1e-10]];
    if[`df1 in key c; .tst.assert_approx[nm,"df";`float$res`df;`float$(c`df1;c`df2);1e-10]];
    $[`ci_lo in key c;
      [.tst.assert_approx[nm,"ci_lo";(res`ci)0;c`ci_lo;1e-9];
       .tst.assert_equal[nm,"ci_hi cap";(res`ci)1;caps 1]];
      [.tst.assert_approx[nm,"ci_hi";(res`ci)1;c`ci_hi;1e-9];
       .tst.assert_equal[nm,"ci_lo cap";(res`ci)0;caps 0]]];
    i+:1];
 };

/ Parametric tests (wave 9a). p-values 1e-9 for pt/pf-based tests; proptest
/ uses pnorm, which has a 5e-7 floor, so 1e-6.
-1 "\nOne-sided parametric tests:";
.tst.run_alt_cases["ttest1_alt";refh`ttest1_alt;{[c] .htest.ttest1_alt[c`x;c`mu0;`$c`alt]};1e-10;1e-9;(-0w;0w)];
.tst.run_alt_cases["ttest2_alt";refh`ttest2_alt;{[c] .htest.ttest2_alt[c`x;c`y;`$c`alt]};1e-10;1e-9;(-0w;0w)];
.tst.run_alt_cases["welch_alt";refh`welch_alt;{[c] .htest.welch_alt[c`x;c`y;`$c`alt]};1e-10;1e-9;(-0w;0w)];
.tst.run_alt_cases["ttest_paired_alt";refh`ttest_paired_alt;{[c] .htest.ttest_paired_alt[c`x;c`y;`$c`alt]};1e-10;1e-9;(-0w;0w)];
.tst.run_alt_cases["ftest_alt";refh`ftest_alt;{[c] .htest.ftest_alt[c`x;c`y;`$c`alt]};1e-10;1e-9;(0f;0w)];
.tst.run_alt_cases["cortest_alt";refh`cortest_alt;{[c] .htest.cortest_alt[c`x;c`y;`$c`alt]};1e-10;1e-9;(-1f;1f)];
.tst.run_alt_cases["proptest_alt";refh`proptest_alt;{[c] .htest.proptest_alt[c`x;c`n;c`p0;`$c`alt]};1e-6;1e-6;(0f;1f)];

/ Nonparametric tests (wave 9b). The CI is (0n;0n) in every direction.
/ p-values: 1e-6 for the pnorm-based tests (pnorm floor), 1e-9 for one-sided KS.
.tst.run_alt_np_cases:{[name;cases;fn;stol;ptol]
  i:0;
  while[i<count cases;
    c:cases i;
    nm:name,"[",string[i],"/",(c`alt),"] ";
    res:fn c;
    .tst.assert_approx[nm,"statistic";`float$res`statistic;`float$c`statistic;stol];
    .tst.assert_approx[nm,"p_value";res`p_value;c`p_value;ptol];
    .tst.assert_equal[nm,"alternative";res`alternative;c`alt];
    .tst.assert[nm,"ci is (0n;0n)";all null res`ci];
    i+:1];
 };

-1 "\nOne-sided nonparametric tests:";
refn:.j.k raze read0 `:tests/reference/nonparam.json;
.tst.run_alt_np_cases["mannwhitney_alt";refn`mannwhitney_alt;{[c] .htest.mannwhitney_alt[c`x;c`y;`$c`alt]};1e-10;1e-6];
.tst.run_alt_np_cases["wilcoxon_alt";refn`wilcoxon_alt;{[c] .htest.wilcoxon_alt[c`x;c`y;`$c`alt]};1e-10;1e-6];
.tst.run_alt_np_cases["ks_alt";refn`ks_alt;{[c] .htest.ks_alt[c`x;c`y;`$c`alt]};1e-10;1e-9];
