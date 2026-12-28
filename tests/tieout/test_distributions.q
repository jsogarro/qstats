/ test_distributions.q — Tie-out tests for normal distribution
/ Compare against scipy reference values

-1 "\n--- Normal Distribution Tie-Out Tests ---";

/ Load reference data
ref:.j.k raze read0 `:tests/reference/distributions.json;
norm_ref:ref`normal;

/ Test dnorm
-1 "\nTesting .dist.dnorm:";
dnorm_data:norm_ref`dnorm;
dnorm_x:dnorm_data`x;
dnorm_mu:dnorm_data`mu;
dnorm_sigma:dnorm_data`sigma;
dnorm_expected:dnorm_data`y;
dnorm_actual:.dist.dnorm[dnorm_x;dnorm_mu;dnorm_sigma];
{.tst.assert_approx["dnorm(x=",string[x],")";y;z;1e-10]}'[dnorm_x;dnorm_actual;dnorm_expected];

/ Test pnorm (standard normal)
-1 "\nTesting .dist.pnorm (standard):";
pnorm_data:norm_ref`pnorm;
pnorm_x:pnorm_data`x;
pnorm_mu:pnorm_data`mu;
pnorm_sigma:pnorm_data`sigma;
pnorm_expected:pnorm_data`y;
pnorm_actual:.dist.pnorm[pnorm_x;pnorm_mu;pnorm_sigma];
{.tst.assert_approx["pnorm(x=",string[x],")";y;z;1e-15]}'[pnorm_x;pnorm_actual;pnorm_expected];

/ Test pnorm (non-standard)
-1 "\nTesting .dist.pnorm (non-standard):";
pnorm_ns:norm_ref`pnorm_nonstandard;
pnorm_ns_x:pnorm_ns`x;
pnorm_ns_mu:pnorm_ns`mu;
pnorm_ns_sigma:pnorm_ns`sigma;
pnorm_ns_expected:pnorm_ns`y;
pnorm_ns_actual:.dist.pnorm[pnorm_ns_x;pnorm_ns_mu;pnorm_ns_sigma];
{.tst.assert_approx["pnorm(x=",string[x],", mu=5, sigma=2)";y;z;1e-15]}'[pnorm_ns_x;pnorm_ns_actual;pnorm_ns_expected];

/ Test pnorm (body & extreme tails, relative error)
-1 "\nTesting .dist.pnorm (tails):";
pnorm_t:norm_ref`pnorm_tails;
pnorm_t_x:pnorm_t`x;
pnorm_t_expected:pnorm_t`y;
pnorm_t_actual:.dist.pnorm[pnorm_t_x;pnorm_t`mu;pnorm_t`sigma];
{[x;a;e]
  rel:$[null a;0n;(abs a-e)%e];
  tol:$[10f<abs x;1e-12;1e-13];
  .tst.assert_approx["pnorm_tail(x=",string[x],") rel_err";rel;0f;tol]
 }'[pnorm_t_x;pnorm_t_actual;pnorm_t_expected];
.tst.assert_equal["pnorm(0n;0;1) propagates null";.dist.pnorm[0n;0f;1f];0n];
.tst.assert_equal["pnorm(-0w;0;1) = 0";.dist.pnorm[-0w;0f;1f];0f];
.tst.assert_equal["pnorm(0w;0;1) = 1";.dist.pnorm[0w;0f;1f];1f];
.tst.assert_equal["pnorm(empty) returns typed empty float";.dist.pnorm[`float$();0f;1f];`float$()];
.tst.assert_equal["pnorm(()) returns typed empty float";.dist.pnorm[();0f;1f];`float$()];
.tst.assert_equal["pnorm(|z|>=38.5 lower cutoff)";.dist.pnorm[-38.5 -40f;0f;1f];0 0f];
.tst.assert_equal["pnorm(|z|>=38.5 upper cutoff)";.dist.pnorm[38.5 40f;0f;1f];1 1f];
.tst.assert_equal["pnorm finite z-overflow";.dist.pnorm[-1e308 1e308;0f;1e-10];0 1f];
.tst.assert_approx["pnorm intermediate (x-mu) +overflow with large sigma";.dist.pnorm[1e308;-1e308;1e308];.dist.pnorm[2f;0f;1f];1e-15];
.tst.assert_approx["pnorm intermediate (x-mu) -overflow with large sigma";.dist.pnorm[-1e308;1e308;1e308];.dist.pnorm[-2f;0f;1f];1e-15];
.tst.assert_equal["pnorm mixed null/inf vector";.dist.pnorm[(-0w;0f;0n;0w);0f;1f];(0f;0.5;0n;1f)];
.tst.assert_equal["pnorm integer scalar 0";.dist.pnorm[0;0;1];0.5];
.tst.assert_approx["pnorm integer vector -1 0 1";.dist.pnorm[-1 0 1;0;1];.dist.pnorm[-1 0 1f;0f;1f];1e-15];
.tst.assert_equal["pnorm integer null 0N";.dist.pnorm[0N;0;1];0n];
.tst.assert_equal["pnorm integer +0W (large sigma)";.dist.pnorm[0W;0f;1e20];1f];
.tst.assert_equal["pnorm integer -0W (large sigma)";.dist.pnorm[-0W;0f;1e20];0f];
.tst.assert_equal["pnorm integer +0Wi (large sigma)";.dist.pnorm[0Wi;0f;1e10];1f];
.tst.assert_equal["pnorm integer -0Wi (large sigma)";.dist.pnorm[-0Wi;0f;1e10];0f];
.tst.assert_equal["pnorm integer +0Wh (large sigma)";.dist.pnorm[0Wh;0f;1e5];1f];
.tst.assert_equal["pnorm integer -0Wh (large sigma)";.dist.pnorm[-0Wh;0f;1e5];0f];
.tst.assert_approx["pnorm >2^53 exact integer diff (x-mu=1)";.dist.pnorm[9007199254740993;9007199254740992;1];.dist.pnorm[1f;0f;1f];1e-15];
.tst.assert_approx["pnorm >2^53 exact negative integer diff";.dist.pnorm[-9007199254740993;-9007199254740992;1];.dist.pnorm[-1f;0f;1f];1e-15];

/ Test qnorm
-1 "\nTesting .dist.qnorm:";
qnorm_data:norm_ref`qnorm;
qnorm_p:qnorm_data`p;
qnorm_mu:qnorm_data`mu;
qnorm_sigma:qnorm_data`sigma;
qnorm_expected:qnorm_data`y;
qnorm_actual:.dist.qnorm[qnorm_p;qnorm_mu;qnorm_sigma];
{.tst.assert_approx["qnorm(p=",string[x],")";y;z;1e-12*$[0f=z;1f;abs z]]}'[qnorm_p;qnorm_actual;qnorm_expected];

/=============================================================================
/ CHI-SQUARED DISTRIBUTION TESTS
/=============================================================================

-1 "\n--- Chi-Squared Distribution Tie-Out Tests ---";

chisq_ref:ref`chisq;

/ Test dchisq, pchisq, qchisq for each df
test_chisq_df:{[df_key]
  -1 "\nTesting chi-squared with ",string[df_key],":";
  df_data:chisq_ref[df_key];
  df:df_data`df;

  / Test dchisq
  dchisq_data:df_data`dchisq;
  dchisq_x:dchisq_data`x;
  dchisq_expected:dchisq_data`y;
  dchisq_actual:.dist.dchisq[dchisq_x;df];
  {[df;x;y;z] .tst.assert_approx["dchisq(x=",string[x],",df=",string[df],")";y;z;1e-10]}[df]'[dchisq_x;dchisq_actual;dchisq_expected];

  / Test pchisq
  pchisq_data:df_data`pchisq;
  pchisq_x:pchisq_data`x;
  pchisq_expected:pchisq_data`y;
  pchisq_actual:.dist.pchisq[pchisq_x;df];
  {[df;x;y;z] .tst.assert_approx["pchisq(x=",string[x],",df=",string[df],")";y;z;1e-10]}[df]'[pchisq_x;pchisq_actual;pchisq_expected];

  / Test qchisq (1e-10 matches documented Halley log-space precision)
  qchisq_data:df_data`qchisq;
  qchisq_p:qchisq_data`p;
  qchisq_expected:qchisq_data`y;
  qchisq_actual:.dist.qchisq[qchisq_p;df];
  {[df;x;y;z] .tst.assert_approx["qchisq(p=",string[x],",df=",string[df],")";y;z;1e-10]}[df]'[qchisq_p;qchisq_actual;qchisq_expected];

  / Test qchisq extreme tails (Halley log-space precision <= 1e-10)
  qchisq_ext_data:df_data`qchisq_extreme;
  qchisq_ext_p:qchisq_ext_data`p;
  qchisq_ext_expected:qchisq_ext_data`y;
  qchisq_ext_actual:.dist.qchisq[qchisq_ext_p;df];
  {[df;x;y;z] .tst.assert_approx["qchisq_extreme(p=",string[x],",df=",string[df],")";y;z;1e-10]}[df]'[qchisq_ext_p;qchisq_ext_actual;qchisq_ext_expected];
 };

test_chisq_df each `df_1`df_2`df_5`df_10`df_20;

/ Test qchisq for small and non-integer df (round-trip and scipy tie-out)
-1 "\nTesting .dist.qchisq for small/non-integer df:";
{[c]
  df:c`df;
  ps:c`p;
  ey:c`y;
  ay:.dist.qchisq[ps;df];
  rt:.dist.pchisq[ay;df];
  {[df;p;r] .tst.assert_approx["pchisq(qchisq(",string[p],",",string[df],"))";r;p;1e-10*p&1f-p]}[df]'[ps;rt];
  {[df;p;a;e]
    rel:$[null a;0n;(abs a-e)%e];
    .tst.assert_approx["qchisq(p=",string[p],",df=",string[df],") rel_err";rel;0f;1e-8]
   }[df]'[ps;ay;ey]
 } each ref`chisq_small_df;

/ Test qchisq at large df, non-integer df > 2 with small/large p, and flat tail
-1 "\nTesting .dist.qchisq large df and non-integer df > 2:";
q5000:.dist.qchisq_scalar[0.5;5000f];
.tst.assert_approx["qchisq(0.5, df=5000) rel_err";(abs q5000-4999.33334913811)%4999.33334913811;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(0.5, 5000))";.dist.pchisq[q5000;5000f];0.5;1e-10];
q10000:.dist.qchisq_scalar[0.5;10000f];
.tst.assert_approx["qchisq(0.5, df=10000) rel_err";(abs q10000-9999.333341235144)%9999.333341235144;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(0.5, 10000))";.dist.pchisq[q10000;10000f];0.5;1e-10];
q25_lo:.dist.qchisq_scalar[1e-8;2.5];
.tst.assert_approx["qchisq(1e-8, df=2.5) rel_err";(abs q25_lo-8.7986280312983511e-7)%8.7986280312983511e-7;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(1e-8, 2.5))";.dist.pchisq[q25_lo;2.5];1e-8;1e-18];
q25_hi:.dist.qchisq_scalar[0.9999;2.5];
.tst.assert_approx["qchisq(0.9999, df=2.5) rel_err";(abs q25_hi-19.810399317201707)%19.810399317201707;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(0.9999, 2.5))";.dist.pchisq[q25_hi;2.5];0.9999;1e-13];
q1000_lo:.dist.qchisq_scalar[1e-12;1000f];
.tst.assert_approx["qchisq(1e-12, df=1000) rel_err";(abs q1000_lo-716.94947878949768)%716.94947878949768;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(1e-12, 1000))";.dist.pchisq[q1000_lo;1000f];1e-12;1e-20];
q1000_hi:.dist.qchisq_scalar[1f-1e-12;1000f];
.tst.assert_approx["qchisq(1-1e-12, df=1000) rel_err";(abs q1000_hi-1347.6202217584653)%1347.6202217584653;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(1-1e-12, 1000))";.dist.pchisq[q1000_hi;1000f];1f-1e-12;1e-13];
q1e6_lo:.dist.qchisq_scalar[1e-12;1e6];
.tst.assert_approx["qchisq(1e-12, df=1e6) rel_err";(abs q1e6_lo-990084.03669372469)%990084.03669372469;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(1e-12, 1e6))";.dist.pchisq[q1e6_lo;1e6];1e-12;1e-20];
q1e10_hi:.dist.qchisq_scalar[1f-1e-12;1e10];
.tst.assert_approx["qchisq(1-1e-12, df=1e10) rel_err";(abs q1e10_hi-10000994859.002157)%10000994859.002157;0f;1e-9];
.tst.assert_approx["pchisq(qchisq(1-1e-12, 1e10))";.dist.pchisq[q1e10_hi;1e10];1f-1e-12;1e-13];
.tst.assert_approx["pchisq(1e8, df=1e8)";first .dist.pchisq[1e8;1e8];0.5000188063;1e-7];
q1e8_50:.dist.qchisq_scalar[0.5;1e8];
.tst.assert_approx["qchisq(0.5, df=1e8) rel_err";(abs q1e8_50-99999999.33333333)%99999999.33333333;0f;1e-9];
q1e10_01:.dist.qchisq_scalar[0.01;1e10];
.tst.assert_approx["qchisq(0.01, df=1e10) rel_err";(abs q1e10_01-9999671007.6698399)%9999671007.6698399;0f;1e-9];
q1e10_50:.dist.qchisq_scalar[0.5;1e10];
.tst.assert_approx["qchisq(0.5, df=1e10) rel_err";(abs q1e10_50-9999999999.3333333)%9999999999.3333333;0f;1e-9];
.tst.assert_approx["gammainc(1e16, 1e16)";.special.gammainc[1e16;1e16];0.5;1e-6];
q1e20_50:.dist.qchisq_scalar[0.5;1e20];
q1e20_99:.dist.qchisq_scalar[0.99;1e20];
.tst.assert_approx["qchisq(0.5, df=1e20) rel_err";(abs q1e20_50-1e20)%1e20;0f;1e-12];
.tst.assert["qchisq(0.99, df=1e20) finite and > median";(q1e20_99<0w) and q1e20_99>q1e20_50];
.tst.assert_approx["qchisq(0.99, df=1e20) z-shift";(q1e20_99-1e20)%sqrt 2e20;.dist.qnorm_scalar[0.99;0f;1f];5e-3];
/ Small-df upper-tail quantiles (no 1-P cancellation in Q)
q_sm13:.dist.qchisq_scalar[1f-1e-12;1e-13];
.tst.assert_approx["qchisq(1-1e-12, df=1e-13) rel_err";(abs q_sm13-2.3155327442180767e-9)%2.3155327442180767e-9;0f;1e-9];
q_sm14:.dist.qchisq_scalar[1f-1e-12;1e-14];
.tst.assert_approx["qchisq(1-1e-12, df=1e-14) rel_err";(abs q_sm14-1.560894337193793e-87)%1.560894337193793e-87;0f;1e-9];
/ Very large df round-trips across Wilson-Hilferty regime
.tst.assert_approx["pchisq(qchisq(0.5, 1e25))";first .dist.pchisq[.dist.qchisq_scalar[0.5;1e25];1e25];0.5;1e-6];
.tst.assert_approx["pchisq(qchisq(0.99, 1e25))";first .dist.pchisq[.dist.qchisq_scalar[0.99;1e25];1e25];0.99;1e-4];
.tst.assert_approx["pchisq(qchisq(0.5, 1e30))";first .dist.pchisq[.dist.qchisq_scalar[0.5;1e30];1e30];0.5;1e-6];
.tst.assert_approx["pchisq(qchisq(0.99, 1e30))";first .dist.pchisq[.dist.qchisq_scalar[0.99;1e30];1e30];0.99;5e-3];
.tst.assert_approx["pchisq(qchisq(0.5, 2e150))";first .dist.pchisq[.dist.qchisq_scalar[0.5;2e150];2e150];0.5;1e-10];
q1e308_50:.dist.qchisq_scalar[0.5;1e308];
q1e308_99:.dist.qchisq_scalar[0.99;1e308];
.tst.assert["qchisq(0.5, df=1e308) exact without lgamma overflow";0f=q1e308_50-1e308];
.tst.assert["qchisq(0.99, df=1e308) finite and >= median";(not null q1e308_99) and (q1e308_99<0w) and q1e308_99>=q1e308_50];
/ Upper-tail near-1 probability (q tolerant comparison bypass), underflow to 0, and df=9e14 accuracy
q_near1:.dist.qchisq_scalar[0.999999999999999;2f];
.tst.assert_approx["qchisq(0.999999999999999, df=2) rel_err";(abs q_near1-neg 2f*log 1f-0.999999999999999)%neg 2f*log 1f-0.999999999999999;0f;1e-10];
.tst.assert_equal["qchisq(0.5, df=0.001) underflows to 0f";.dist.qchisq_scalar[0.5;0.001];0f];
.tst.assert_approx["pchisq(qchisq(0.5, 9e14))";first .dist.pchisq[.dist.qchisq_scalar[0.5;9e14];9e14];0.5;1e-8];
.tst.assert_approx["qchisq(1-1e-12, df=20)";.dist.qchisq_scalar[1f-1e-12;20f];100.55982261205966;1e-10];

/=============================================================================
/ STUDENT'S T DISTRIBUTION TESTS
/=============================================================================

-1 "\n--- Student's t Distribution Tie-Out Tests ---";

t_ref:ref`t;

/ Test dt, pt, qt for each df
test_t_df:{[df_key]
  -1 "\nTesting t-distribution with ",string[df_key],":";
  df_data:t_ref[df_key];
  df:df_data`df;

  / Test dt
  dt_data:df_data`dt;
  dt_x:dt_data`x;
  dt_expected:dt_data`y;
  dt_actual:.dist.dt[dt_x;df];
  {[df;x;y;z] .tst.assert_approx["dt(x=",string[x],",df=",string[df],")";y;z;1e-10]}[df]'[dt_x;dt_actual;dt_expected];

  / Test pt
  pt_data:df_data`pt;
  pt_x:pt_data`x;
  pt_expected:pt_data`y;
  pt_actual:.dist.pt[pt_x;df];
  {[df;x;y;z] .tst.assert_approx["pt(x=",string[x],",df=",string[df],")";y;z;1e-10]}[df]'[pt_x;pt_actual;pt_expected];

  / Test qt (keep original 1e-6 tolerance)
  qt_data:df_data`qt;
  qt_p:qt_data`p;
  qt_expected:qt_data`y;
  qt_actual:.dist.qt[qt_p;df];
  {[df;x;y;z] .tst.assert_approx["qt(p=",string[x],",df=",string[df],")";y;z;1e-6]}[df]'[qt_p;qt_actual;qt_expected];

  / Test qt extreme tails (Wave 8 Halley precision)
  qt_ext_data:df_data`qt_extreme;
  qt_ext_p:qt_ext_data`p;
  qt_ext_expected:qt_ext_data`y;
  qt_ext_actual:.dist.qt[qt_ext_p;df];
  / Use 5e-8 tolerance to accommodate betainc precision floor at extreme tails for df=1,2
  {[df;x;y;z] .tst.assert_approx["qt_extreme(p=",string[x],",df=",string[df],")";y;z;5e-8]}[df]'[qt_ext_p;qt_ext_actual;qt_ext_expected];
 };

test_t_df each `df_1`df_2`df_5`df_10`df_30;

/ Reference values: mpmath 50-digit roots of the t CDF; SciPy agrees to <1e-10 relative.
.tst._rel_qt:{[nm;p;df;e] .tst.assert_approx[nm;.dist.qt_scalar[p;df];e;1e-9*abs e]};
.tst._rel_qt["qt(0.975, df=0.25) fractional df";0.975;0.25;43640.149267980318];
.tst._rel_qt["qt(1-5e-13, df=9) extreme upper tail";1f-5e-13;9f;55.542894338571248];
.tst._rel_qt["qt(5e-13, df=9) extreme lower tail";5e-13;9f;-55.543444415533474];
.tst._rel_qt["qt(1e-12, df=9)";1e-12;9f;-51.414916023282231];
.tst._rel_qt["qt(0.975, df=9)";0.975;9f;2.262157162798205];
.tst._rel_qt["qt(0.999, df=1)";0.999;1f;318.30883898555016];
.tst._rel_qt["qt(0.9, df=2.5)";0.9;2.5;1.7302509288071768];
.tst._rel_qt["qt(0.6, df=0.1)";0.6;0.1;1.512976170677862];
.tst._rel_qt["qt(0.999999, df=0.5)";0.999999;0.5;102849115625.71901];
.tst.assert_equal["qt(0.5, df=9) is exactly 0";.dist.qt_scalar[0.5;9f];0f];
.tst.assert_approx["pt(qt(0.975, df=0.25), df=0.25) round trip";.dist.pt[.dist.qt_scalar[0.975;0.25];0.25];0.975;1e-9];

/ Two-sided p-values 2*pt[-|t|;df] near t=0 and at large df (mpmath 50-digit references).
.tst._rel:{[nm;a;e] .tst.assert_approx[nm;a;e;1e-9*abs e]};
.tst._rel["2*pt(-1e-8, df=9) near t=0";2f*.dist.pt[-1e-8;9f];0.99999999223930182];
.tst._rel["2*pt(-1e-5, df=1e5)";2f*.dist.pt[-1e-5;1e5];0.99999202117433919];
.tst._rel["2*pt(-2, df=1e9) large df";2f*.dist.pt[-2f;1e9];0.045500264166313247];
.tst._rel["pf(0.01; 1, 1e9) large df2";.dist.pf[0.01;1f;1e9];0.079655674534011859];
.tst._rel["pf(1e-5; 1, 1e5)";.dist.pf[1e-5;1f;1e5];0.002523122008950639];
.tst._rel["betainc(1e-9; 0.5, 4.5e8)";.special.betainc[1e-9;0.5;4.5e8];0.65721828883868179];
/ Caller holds both x and 1-x: x=9/(9+s), y=s/(9+s) with s=t^2=1e-16 keeps the tiny complement.
.tst._rel["betainc_xy near x=1 (Wald F p-value, stat=1e-16)";.special.betainc_xy[9f%9f+1e-16;1e-16%9f+1e-16;4.5;0.5];0.99999999223930182];

/=============================================================================
/ F DISTRIBUTION TESTS
/=============================================================================

-1 "\n--- F Distribution Tie-Out Tests ---";

f_ref:ref`f;

/ Test df, pf, qf for each df pair
test_f_df:{[df_key]
  -1 "\nTesting F-distribution with ",string[df_key],":";
  df_data:f_ref[df_key];
  df1:df_data`df1;
  df2:df_data`df2;

  / Test df (PDF)
  df_pdf_data:df_data`df;
  df_x:df_pdf_data`x;
  df_expected:df_pdf_data`y;
  df_actual:.dist.df[df_x;df1;df2];
  {[d1;d2;x;y;z] .tst.assert_approx["df(x=",string[x],",df1=",string[d1],",df2=",string[d2],")";y;z;1e-10]}[df1;df2]'[df_x;df_actual;df_expected];

  / Test pf
  pf_data:df_data`pf;
  pf_x:pf_data`x;
  pf_expected:pf_data`y;
  pf_actual:.dist.pf[pf_x;df1;df2];
  {[d1;d2;x;y;z] .tst.assert_approx["pf(x=",string[x],",df1=",string[d1],",df2=",string[d2],")";y;z;1e-10]}[df1;df2]'[pf_x;pf_actual;pf_expected];

  / Test qf
  qf_data:df_data`qf;
  qf_p:qf_data`p;
  qf_expected:qf_data`y;
  qf_actual:.dist.qf[qf_p;df1;df2];
  / 1e-6 matches qt/qchisq tolerances and the plan's quantile-accuracy spec
  / (1e-6 central, ~4e-6 extreme tails). The residual at p=0.99, df=(1,1)
  / propagates from betainc precision near z=1 (Wave 1 limitation).
  {[d1;d2;x;y;z] .tst.assert_approx["qf(p=",string[x],",df1=",string[d1],",df2=",string[d2],")";y;z;1e-6]}[df1;df2]'[qf_p;qf_actual;qf_expected];
 };

test_f_df each `df_1_1`df_5_2`df_5_10`df_10_10`df_20_20;

/=============================================================================
/ UNIFORM DISTRIBUTION TESTS
/=============================================================================

-1 "\n--- Uniform Distribution Tie-Out Tests ---";

unif_ref:ref`uniform;

/ Test dunif (0,1)
-1 "\nTesting .dist.dunif (0,1):";
dunif_data:unif_ref`dunif_01;
dunif_x:dunif_data`x;
dunif_a:dunif_data`a;
dunif_b:dunif_data`b;
dunif_expected:dunif_data`y;
dunif_actual:.dist.dunif[dunif_x;dunif_a;dunif_b];
{.tst.assert_approx["dunif(x=",string[x],")";y;z;1e-10]}'[dunif_x;dunif_actual;dunif_expected];

/ Test punif (0,1)
-1 "\nTesting .dist.punif (0,1):";
punif_data:unif_ref`punif_01;
punif_x:punif_data`x;
punif_a:punif_data`a;
punif_b:punif_data`b;
punif_expected:punif_data`y;
punif_actual:.dist.punif[punif_x;punif_a;punif_b];
{.tst.assert_approx["punif(x=",string[x],")";y;z;1e-10]}'[punif_x;punif_actual;punif_expected];

/ Test qunif (0,1)
-1 "\nTesting .dist.qunif (0,1):";
qunif_data:unif_ref`qunif_01;
qunif_p:qunif_data`p;
qunif_a:qunif_data`a;
qunif_b:qunif_data`b;
qunif_expected:qunif_data`y;
qunif_actual:.dist.qunif[qunif_p;qunif_a;qunif_b];
{.tst.assert_approx["qunif(p=",string[x],")";y;z;1e-10]}'[qunif_p;qunif_actual;qunif_expected];

/ Test dunif (custom range 5,10)
-1 "\nTesting .dist.dunif (5,10):";
dunif_c:unif_ref`dunif_custom;
dunif_c_x:dunif_c`x;
dunif_c_a:dunif_c`a;
dunif_c_b:dunif_c`b;
dunif_c_expected:dunif_c`y;
dunif_c_actual:.dist.dunif[dunif_c_x;dunif_c_a;dunif_c_b];
{.tst.assert_approx["dunif(x=",string[x],", a=5, b=10)";y;z;1e-10]}'[dunif_c_x;dunif_c_actual;dunif_c_expected];
