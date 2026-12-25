/ test_random_variates.q -- Statistical property tests for .dist.r* generators
/ Per Wave 2 plan sections 1.4, 2.4, 3.4, 4.4.
/ Approach: count fraction of samples <= theoretical p-th quantile; should ~= p.

-1 "\n--- Random Variate Statistical Tests ---";

orig_s_rv:system "S";
system "S 2026";
N:10000;
TOL:0.015;

.tst.assert_emp_quantile:{[nm;samples;threshold;p]
  / Guard: if the theoretical quantile returned null (q/t/chisq/f Newton-Raphson
  / divergence), report that explicitly rather than masking it as a low emp pct.
  if[null threshold;
    .tst.fail+:1; .tst.failures,:enlist nm;
    -1 "  FAIL: ",nm," (threshold is null — likely q* Newton-Raphson divergence)";
    :()];
  emp:(count samples where samples<=threshold)%count samples;
  .tst.assert_approx[nm;`float$emp;`float$p;TOL]
 };

/ ====================================================================
/ CHI-SQUARED
/ ====================================================================
-1 "\nTesting .dist.rchisq:";

test_rchisq:{[df]
  samples:.dist.rchisq[N;df];
  thresh:.dist.qchisq[0.95;df];
  .tst.assert_emp_quantile["rchisq df=",(string df)," 95th pct";samples;thresh;0.95]
 };
test_rchisq each 0.4,1f,1.5,2f,2.5,5f,10f,20f;
.tst.assert_equal["rgamma n=0 float[]";.dist.rgamma[0;1.5;0.5];`float$()];
.tst.assert_equal["rchisq n=0 float[]";.dist.rchisq[0;2.5];`float$()];
$[5e-324>0f;
  [.tst.assert_equal["qchisq_scalar subnormal df=5e-324 returns 0f";.dist.qchisq_scalar[0.5;5e-324];0f];
   .tst.assert_equal["rchisq subnormal df=5e-324 returns 5#0f";.dist.rchisq[5;5e-324];5#0f]];
  [.tst.assert_throws["qchisq_scalar underflowed 5e-324 signals";{.dist.qchisq_scalar[0.5;5e-324]}];
   .tst.assert_throws["rchisq underflowed 5e-324 signals";{.dist.rchisq[5;5e-324]}]]];
system "S 42";
samp_c17:.dist.rchisq[20000;1e17];
.tst.assert_approx["rchisq(20000, df=1e17) standardized sd";dev (samp_c17-1e17)%sqrt 2e17;1f;0.03];
.tst.assert["rgamma(10, 1e25, 2) non-degenerate draws";1<count distinct .dist.rgamma[10;1e25;2f]];
samp_g308:.dist.rgamma[5;1e308;2f];
.tst.assert["rgamma(5, 1e308, 2) finite near 5e307";(5=count samp_g308) and all (samp_g308>4.9e307) and samp_g308<5.1e307];
system "S 2026";

samp_c:.dist.rchisq[N;10f];
.tst.assert_approx["rchisq df=10 mean";avg samp_c;10f;0.2];
.tst.assert_approx["rchisq df=10 var";var samp_c;20f;0.8];

/ ====================================================================
/ STUDENT'S T
/ ====================================================================
-1 "\nTesting .dist.rt:";

test_rt:{[df]
  samples:.dist.rt[N;df];
  thresh:.dist.qt[0.975;df];
  .tst.assert_emp_quantile["rt df=",(string df)," 97.5th pct";samples;thresh;0.975]
 };
test_rt each 0.5,1f,1.5,2f,2.5,5f,10f,30f;
.tst.assert_equal["rt n=0 float[]";.dist.rt[0;2.5];`float$()];
samp_t_tiny:.dist.rt[2000;0.005];
.tst.assert_equal["rt small df=0.005 no nulls";sum null samp_t_tiny;0i];
.tst.assert["rt small df=0.005 finite above 1e170";0<sum (1e170<abs samp_t_tiny) and 0w>abs samp_t_tiny];
$[5e-324>0f;
  [samp_t_sub:.dist.rt[5;5e-324];
   .tst.assert["rt subnormal df=5e-324 no nulls and infinite";(0i=sum null samp_t_sub) and all 0w=abs samp_t_sub]];
  .tst.assert_throws["rt underflowed 5e-324 signals";{.dist.rt[5;5e-324]}]];

samp_t:.dist.rt[N;5f];
med_t:(asc samp_t)`long$N%2;
.tst.assert_approx["rt df=5 median";med_t;0f;0.1];

/ ====================================================================
/ F
/ ====================================================================
-1 "\nTesting .dist.rf:";

test_rf:{[df1;df2]
  samples:.dist.rf[N;df1;df2];
  thresh:.dist.qf[0.95;df1;df2];
  .tst.assert_emp_quantile["rf df=",(string df1),",",(string df2)," 95th pct";samples;thresh;0.95]
 };
test_rf[0.5;1.5];
test_rf[1.5;0.5];
test_rf[1f;1f];
test_rf[0.5;5f];
test_rf[1f;10f];
test_rf[5f;0.5];
test_rf[5f;2f];
test_rf[5f;10f];
test_rf[10f;10f];
test_rf[20f;20f];
.tst.assert_equal["rf n=0 float[]";.dist.rf[0;2.5;5.5];`float$()];
samp_f_tiny:.dist.rf[2000;0.005;0.005];
.tst.assert_equal["rf small df=(0.005,0.005) no nulls";sum null samp_f_tiny;0i];
.tst.assert["rf small df=(0.005,0.005) finite above 1e100 and below 1e-100";(0<sum (samp_f_tiny>1e100)&samp_f_tiny<0w) and 0<sum (samp_f_tiny>0f)&samp_f_tiny<1e-100];
system "S 42";
samp_f_dmin:.dist.rf[500;3e-308;3e-308];
.tst.assert["rf near-DBL_MIN df=(3e-308,3e-308) no nulls non-negative";(0i=sum null samp_f_dmin) and (500=count samp_f_dmin) and all samp_f_dmin>=0f];
.tst.assert_approx["rf near-DBL_MIN df=(3e-308,3e-308) median-1 symmetry";avg samp_f_dmin>1f;0.5;0.08];
samp_f_asym:.dist.rf[5000;5e-308;3e-308];
.tst.assert_approx["rf asymmetric near-DBL_MIN df=(5e-308,3e-308) P(X>1)";avg samp_f_asym>1f;0.625;0.03];
$[5e-324>0f;
  [samp_f_sub:.dist.rf[5;5e-324;5e-324];
   .tst.assert["rf subnormal df=(5e-324,5e-324) no nulls in {0,0w}";(0i=sum null samp_f_sub) and all samp_f_sub in 0 0wf];
   .tst.assert_equal["rf asymmetric subnormal df=(5e-324,0.5)";.dist.rf[5;5e-324;0.5];5#0f];
   .tst.assert_equal["rf asymmetric subnormal df=(0.5,5e-324)";.dist.rf[5;0.5;5e-324];5#0w];
   .tst.assert_equal["rf asymmetric subnormal df=(5e-324,5)";.dist.rf[5;5e-324;5f];5#0f];
   .tst.assert_equal["rf asymmetric subnormal df=(5,5e-324)";.dist.rf[5;5f;5e-324];5#0w];
   .tst.assert_equal["rf non-zero subnormal df=(1e-320,1)";.dist.rf[5;1e-320;1f];5#0f]];
  .tst.assert_throws["rf underflowed 5e-324 signals";{.dist.rf[5;5e-324;5e-324]}]];
system "S 2026";

/ ====================================================================
/ UNIFORM
/ ====================================================================
-1 "\nTesting .dist.runif:";

samp_u:.dist.runif[N;0f;1f];
.tst.assert_approx["runif(0,1) mean";avg samp_u;0.5;0.02];
.tst.assert["runif(0,1) min in range";((min samp_u)>=0f) & (min samp_u)<1f];
.tst.assert["runif(0,1) max in range";((max samp_u)>0f) & (max samp_u)<=1f];
.tst.assert_emp_quantile["runif(0,1) 50th pct";samp_u;0.5;0.5];
.tst.assert_emp_quantile["runif(0,1) 25th pct";samp_u;0.25;0.25];

samp_u2:.dist.runif[N;5f;10f];
.tst.assert_approx["runif(5,10) mean";avg samp_u2;7.5;0.1];
.tst.assert["runif(5,10) min in range";((min samp_u2)>=5f) & (min samp_u2)<10f];
.tst.assert["runif(5,10) max in range";((max samp_u2)>5f) & (max samp_u2)<=10f];
.tst.assert_emp_quantile["runif(5,10) 50th pct";samp_u2;7.5;0.5];

samp_u3:.dist.runif[N;-2f;3f];
.tst.assert_approx["runif(-2,3) mean";avg samp_u3;0.5;0.1];
system "S ",string orig_s_rv;
