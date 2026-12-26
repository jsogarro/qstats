/ test_dist_extra.q -- Tie-out tests for Wave 7 additional distributions:
/ beta, gamma, binomial, Poisson, exponential. Compares against scipy.stats.

-1 "\n--- Additional Distributions Tie-Out ---";

ref:.j.k raze read0 `:tests/reference/dist_extra.json;

/ ---------- Beta ----------
-1 "\nBeta:";
test_beta:{[k]
  g:ref[`beta;k];
  aa:g`alpha; bb:g`beta;
  -1 "  ",string[k],": a=",(string aa),", b=",string bb;
  d:g`dbeta;
  .tst.assert_approx["dbeta(",string[k],")";`float$.dist.dbeta[d`x;aa;bb];`float$d`y;1e-10];
  pd:g`pbeta;
  .tst.assert_approx["pbeta(",string[k],")";`float$.dist.pbeta[pd`x;aa;bb];`float$pd`y;1e-10];
  qd:g`qbeta;
  .tst.assert_approx["qbeta(",string[k],")";`float$.dist.qbeta[qd`p;aa;bb];`float$qd`y;1e-6]
 };
test_beta each key ref`beta;

/ ---------- Gamma ----------
-1 "\nGamma:";
test_gamma:{[k]
  g:ref[`gamma;k];
  aa:g`alpha; bb:g`beta;
  d:g`dgamma;
  .tst.assert_approx["dgamma(",string[k],")";`float$.dist.dgamma[d`x;aa;bb];`float$d`y;1e-10];
  pd:g`pgamma;
  .tst.assert_approx["pgamma(",string[k],")";`float$.dist.pgamma[pd`x;aa;bb];`float$pd`y;1e-10];
  qd:g`qgamma;
  .tst.assert_approx["qgamma(",string[k],")";`float$.dist.qgamma[qd`p;aa;bb];`float$qd`y;1e-6]
 };
test_gamma each key ref`gamma;

/ ---------- Binomial ----------
-1 "\nBinomial:";
test_binom:{[k]
  g:ref[`binom;k];
  nn:g`n; pp:g`p;
  d:g`dbinom;
  .tst.assert_approx["dbinom(",string[k],")";`float$.dist.dbinom[d`k;nn;pp];`float$d`y;1e-10];
  pd:g`pbinom;
  .tst.assert_approx["pbinom(",string[k],")";`float$.dist.pbinom[pd`k;nn;pp];`float$pd`y;1e-10];
  qd:g`qbinom;
  .tst.assert_equal["qbinom(",string[k],")";`long$.dist.qbinom[qd`prob;nn;pp];`long$qd`y]
 };
test_binom each key ref`binom;

{[c]
  nn:c`n; pp:c`p; ks:c`k; ey:`float$c`y;
  lbl:"dbinom(n=",(string nn),",p=",(string pp),")";
  .tst.assert_equal[lbl;.dist.dbinom[ks;nn;pp];ey]
 } each ref`dbinom_boundary;
.tst.assert_equal["dbinom scalar(0;10;0) = 1";.dist.dbinom[0;10;0f];1f];
.tst.assert_equal["dbinom scalar(10;10;1) = 1";.dist.dbinom[10;10;1f];1f];
.tst.assert_equal["dbinom scalar(3;10;0) = 0";.dist.dbinom[3;10;0f];0f];
.tst.assert_equal["dbinom scalar(3;10;1) = 0";.dist.dbinom[3;10;1f];0f];
.tst.assert_equal["dbinom scalar(0n;10;0) = 0n";.dist.dbinom[0n;10;0f];0n];
.tst.assert_equal["dbinom scalar(0n;10;1) = 0n";.dist.dbinom[0n;10;1f];0n];
.tst.assert_equal["dbinom scalar(0n;10;0.5) = 0n";.dist.dbinom[0n;10;0.5];0n];
.tst.assert_equal["dbinom scalar(0N;10;0.5) = 0n";.dist.dbinom[0N;10;0.5];0n];
.tst.assert_equal["dbinom vector nulls (p=0)";.dist.dbinom[0 0n 10f;10;0f];1 0n 0f];
.tst.assert_equal["dbinom vector nulls (p=1)";.dist.dbinom[0 0n 10f;10;1f];0 0n 1f];
.tst.assert_equal["dbinom empty float[] (p=0)";.dist.dbinom[`float$();10;0f];`float$()];
.tst.assert_equal["dbinom empty float[] (p=1)";.dist.dbinom[`float$();10;1f];`float$()];
.tst.assert_equal["dbinom empty float[] (p=0.5)";.dist.dbinom[`float$();10;0.5];`float$()];
.tst.assert_equal["dbinom empty () (p=0.5)";.dist.dbinom[();10;0.5];`float$()];
.tst.assert_equal["dbinom(20;10;1-1e-8) = 0";.dist.dbinom[20;10;1f-1e-8];0f];
.tst.assert_equal["dbinom(-10;10;1e-8) = 0";.dist.dbinom[-10;10;1e-8];0f];
.tst.assert_equal["dbinom(13;10;0.5) = 0";.dist.dbinom[13;10;0.5];0f];
.tst.assert_equal["dbinom(-2;10;0.5) = 0";.dist.dbinom[-2;10;0.5];0f];
.tst.assert_equal["dbinom(1.5;10;0.5) = 0";.dist.dbinom[1.5;10;0.5];0f];
.tst.assert_equal["dbinom(-1;10;0) = 0";.dist.dbinom[-1;10;0f];0f];
.tst.assert_equal["dbinom(0w;10;0.5) = 0";.dist.dbinom[0w;10;0.5];0f];
.tst.assert_equal["dbinom(-0w;10;0.5) = 0";.dist.dbinom[-0w;10;0.5];0f];
.tst.assert_equal["dbinom(0W;10;0.5) = 0";.dist.dbinom[0W;10;0.5];0f];
.tst.assert_equal["dbinom(-0W;10;0.5) = 0";.dist.dbinom[-0W;10;0.5];0f];
.tst.assert_equal["dbinom(0Wi;10;0.5) = 0";.dist.dbinom[0Wi;10;0.5];0f];
.tst.assert_equal["dbinom(0Wh;10;0.5) = 0";.dist.dbinom[0Wh;10;0.5];0f];
.tst.assert_equal["dbinom(0W;10;0) = 0";.dist.dbinom[0W;10;0f];0f];
.tst.assert_equal["dbinom(0W;10;1) = 0";.dist.dbinom[0W;10;1f];0f];
.tst.assert_equal["dbinom vector out-of-support & null (p=0.5)";.dist.dbinom[(-2f;0n;1.5;13f;0w;-0w);10;0.5];0 0n 0 0 0 0f];
/ Exact zero-referenced boundary tests (outside kdb+ 1e-14 tolerant float equality)
.tst.assert_approx["dbinom(0;1;1-1e-14)";.dist.dbinom[0;1;1f-1e-14];1f-1f-1e-14;1e-15];
.tst.assert_approx["dbinom(1;1;1-1e-14)";.dist.dbinom[1;1;1f-1e-14];1f-1e-14;1e-15];
.tst.assert_approx["dbinom(1e8-1;1e8;1-1e-14)";.dist.dbinom[99999999;100000000;1f-1e-14];9.991997237610664e-7;1e-12];
.tst.assert_approx["dbinom(1e8;1e8;1-1e-14)";.dist.dbinom[100000000;100000000;1f-1e-14];0.999999000799777;1e-12];
.tst.assert_equal["dbinom non-integer large k (1e14+0.5) = 0";.dist.dbinom[100000000000000.5;100000000000001f;0.5];0f];
.tst.assert_equal["dbinom(n-1,n,n+1;1e15;1) = 0 1 0";.dist.dbinom[999999999999999 1000000000000000 1000000000000001;1000000000000000;1f];0 1 0f];
/ Large-n rare-event and extreme-n accuracy (no lgamma/log1p cancellation or 0w-0w=0n)
.tst.assert_approx["dbinom(5;1e8;1e-8)";.dist.dbinom[5;100000000;1e-8];0.003065661841150611;1e-10];
.tst.assert_approx["dbinom(1;1e12;1e-12)";.dist.dbinom[1;1000000000000;1e-12];0.36787944117162624;1e-10];
.tst.assert_approx["dbinom(0;1e306;1e-306)";.dist.dbinom[0;1e306;1e-306];exp -1f;1e-12];
.tst.assert_equal["dbinom(0;1e306;0.5) = 0";.dist.dbinom[0;1e306;0.5];0f];
/ mk > 64f saddlepoint path (moderate n, extreme n, and high-precision rare-event n)
.tst.assert_approx["dbinom(100;200;0.5)";.dist.dbinom[100;200;0.5];0.05634847900925642;1e-12];
.tst.assert_equal["dbinom(100;1e306;0.5) = 0";.dist.dbinom[100;1e306;0.5];0f];
.tst.assert_approx["dbinom(100;1e306;1e-304) ~ dpois(100;100)";.dist.dbinom[100;1e306;1e-304];.dist.dpois[100;100f];1e-12];
.tst.assert_approx["dbinom(100;1e16;1e-14) ~ dpois(100;100)";.dist.dbinom[100;10000000000000000;1e-14];.dist.dpois[100;100f];1e-12];
.tst.assert_equal["dbinom(100;200;1e-300) = 0 (PMF underflow)";.dist.dbinom[100;200;1e-300];0f];
.tst.assert_equal["dbinom(1e308;1.5e308;0.6) = 0 (x+np overflow)";.dist.dbinom[1e308;1.5e308;0.6];0f];
/ Dyadic large-n saddlepoint compensated mean (k differs from n*p by 2^147 ~ 1.45e14 sigma -> 0f)
.tst.assert_equal["dbinom dyadic compensated mean underflows to 0";.dist.dbinom[(4503599627370497f*2f xexp 150)*0.375;4503599627370497f*2f xexp 150;0.375];0f];
/ Exact 64-bit long support & p=1 point mass above 2^53 (no PMF summing to 2)
.tst.assert_equal["dbinom >2^53 (2^53+0,1; 2^53; 1) = 1 0";.dist.dbinom[9007199254740992 9007199254740993;9007199254740992;1f];1 0f];
.tst.assert_equal["dbinom >2^53 (2^53+0,1,2; 2^53+1; 1) = 0 1 0";.dist.dbinom[9007199254740992 9007199254740993 9007199254740994;9007199254740993;1f];0 1 0f];
.tst.assert_equal["dbinom >2^53 k=n+1 out of support at p=1-1e-15";.dist.dbinom[9007199254740993;9007199254740992;1f-1e-15];0f];
/ Valid in-support k >= 2^52
.tst.assert_equal["dbinom(1e20;1e20;1) = 1";.dist.dbinom[1e20f;1e20f;1f];1f];
/ Unmasked scalar & typed/mixed vector integer-infinity tests (n >= inf_val)
.tst.assert_equal["dbinom unmasked scalar 0Wh (n=32767,p=1)";.dist.dbinom[0Wh;32767;1f];0f];
.tst.assert_equal["dbinom unmasked scalar 0Wi (n=2147483647,p=1)";.dist.dbinom[0Wi;2147483647;1f];0f];
.tst.assert_equal["dbinom unmasked scalar 0W (n=0W,p=1)";.dist.dbinom[0W;"f"$0W;1f];0f];
.tst.assert_equal["dbinom unmasked 5h vector 0Wh";.dist.dbinom[0 0Wh;32767;1f];0 0f];
.tst.assert_equal["dbinom unmasked 6h vector 0Wi";.dist.dbinom[0 0Wi;2147483647;1f];0 0f];
.tst.assert_equal["dbinom unmasked 7h vector 0W";.dist.dbinom[0 0W;"f"$0W;1f];0 0f];
.tst.assert_equal["dbinom unmasked 0h mixed vector (p=0)";.dist.dbinom[(0;0N;0Wh;0Wi;0W);1e20f;0f];1 0n 0 0 0f];
.tst.assert_equal["dbinom unmasked 0h mixed 0Wh (p=1)";.dist.dbinom[(0f;0N;0Wh);32767;1f];0 0n 0f];
.tst.assert_equal["dbinom unmasked 0h mixed 0Wi (p=1)";.dist.dbinom[(0f;0Wi);2147483647;1f];0 0f];
.tst.assert_equal["dbinom unmasked 0h mixed 0W (p=1)";.dist.dbinom[(0f;0W);"f"$0W;1f];0 0f];
db_mix:.dist.dbinom[(0;0N;5f;0W);10;0.5];
.tst.assert_equal["dbinom mixed 0h vector propagates 0N as 0n";db_mix 1;0n];
.tst.assert_approx["dbinom mixed 0h vector non-null entries (p=0.5)";db_mix 0 2 3;0.0009765625 0.24609375 0f;1e-12];

/ ---------- Poisson ----------
-1 "\nPoisson:";
test_pois:{[k]
  g:ref[`poisson;k];
  lam:g`lambda;
  d:g`dpois;
  .tst.assert_approx["dpois(",string[k],")";`float$.dist.dpois[d`k;lam];`float$d`y;1e-10];
  pd:g`ppois;
  .tst.assert_approx["ppois(",string[k],")";`float$.dist.ppois[pd`k;lam];`float$pd`y;1e-10];
  qd:g`qpois;
  .tst.assert_equal["qpois(",string[k],")";`long$.dist.qpois[qd`p;lam];`long$qd`y]
 };
test_pois each key ref`poisson;

/ ---------- Exponential ----------
-1 "\nExponential:";
test_exp:{[k]
  g:ref[`expon;k];
  rate:g`rate;
  d:g`dexp;
  .tst.assert_approx["dexp(",string[k],")";`float$.dist.dexp[d`x;rate];`float$d`y;1e-12];
  pd:g`pexp;
  .tst.assert_approx["pexp(",string[k],")";`float$.dist.pexp[pd`x;rate];`float$pd`y;1e-12];
  qd:g`qexp;
  .tst.assert_approx["qexp(",string[k],")";`float$.dist.qexp[qd`p;rate];`float$qd`y;1e-12]
 };
test_exp each key ref`expon;
