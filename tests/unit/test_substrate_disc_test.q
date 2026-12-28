-1 "\n--- Discrete support, tails and sampling ---";
.tst.assert_equal["nbinom certain success";.dist.dnbinom[-1 0 1;3;1];0 1 0f];
.tst.assert_equal["nbinom endpoints";.dist.qnbinom[0 1;2;0.3];0 0W];
.tst.assert_equal["nbinom degenerate";.dist.qnbinom[0 0.5 1;2;1];0 0 0];
.tst.assert_equal["nbinom jump";.dist.qnbinom[0.25 0.5 0.6875;2;0.5];0 1 2];
.tst.assert_equal["nbinom exact half jump";.dist.qnbinom[0.5 0.5000000000000001;10;0.5];9 10];
.tst.assert_equal["hyper exact half jump";.dist.qhyper[0.5 0.5000000000000001;10;5;9];4 5];
.tst.assert_approx["nbinom large shape";.dist.pnbinom[1000000;1000000;0.5];0.500282094756512;1e-10];
.tst.assert_equal["nbinom extreme lower quantiles";.dist.qnbinom[1e-100 1e-80 1e-50;10000;0.5];7214 7492 7998];
/ 80-digit mpmath sum of the negative binomial masses.
.tst.assert_approx["nbinom lower tail";.dist.pnbinom[7214;10000;0.5]%1.0005743851026997e-100;1f;1e-10];
.tst.assert_approx["nbinom large PMF";.dist.dnbinom[1000000;1000000;0.5];0.0002820947565120314;1e-10];
.tst.assert_approx["nbinom small p";.dist.pnbinom[999999999999;1;1e-12];0.6321205588287423;1e-10];
/ 80-digit mpmath regularized beta at the binary64 success probabilities.
nbWide:.dist.pnbinom[3999999999999997+til 8;2;1e-15];
.tst.assert_approx["nbinom tiny p asymmetric CDF";nbWide;8#0.9084218055563294;1e-10];
.tst.assert["nbinom tiny p monotone";all 0f<=1 _ deltas nbWide];
.tst.assert_approx["nbinom large n asymmetric CDF";.dist.pnbinom[90;1e12;0.9999999999];0.17138491191082055;1e-10];
.tst.assert_approx["nbinom finite long median";.dist.qnbinom[0.5;1;1e-19]%1e19;0.6931471805599453;1e-14];
.tst.assert_equal["nbinom median beyond long";.dist.qnbinom[0.5;1;1e-20];0W];
.tst.assert_equal["geom certain success";.dist.dgeom[0 1 2;1];0 1 0f];
.tst.assert_equal["geom endpoints";.dist.qgeom[0 1;0.3];1 0W];
.tst.assert_equal["geom jumps";.dist.qgeom[0.5 0.75 0.875;0.5];1 2 3];
.tst.assert_equal["geom adjacent jump probabilities";.dist.qgeom[0.5781249999999999 0.578125 0.5781250000000001;0.25];3 3 4];
.tst.assert_equal["geom just above jump";.dist.qgeom[0.50000000000001;0.5];2];
.tst.assert_equal["geom tiny p";.dist.qgeom[0.5;1e-12];693147180560];
.tst.assert_approx["geom tiny CDF";.dist.pgeom[2;1e-20]%2e-20;1f;1e-10];
.tst.assert_equal["hyper endpoints";.dist.qhyper[0 1;30;25;23];18 23];
.tst.assert_equal["hyper zero draws";.dist.qhyper[0.5;8;5;0];0];
.tst.assert_equal["hyper complete census";.dist.phyper[3 4 5;8;4;8];0 1 1f];
censusK:9007199254740992 9007199254740993;
.tst.assert_equal["hyper long census PMF";.dist.dhyper[censusK;9007199254740994;9007199254740993;9007199254740994];0 1f];
.tst.assert_equal["hyper long census CDF";.dist.phyper[censusK;9007199254740994;9007199254740993;9007199254740994];0 1f];
.tst.assert_approx["hyper one omitted PMF";.dist.dhyper[0 1;10000000000000000;1;9999999999999999]%1e-16 1;1 1f;1e-10];
.tst.assert_approx["hyper one omitted CDF";.dist.phyper[0;10000000000000000;1;9999999999999999]%1e-16;1f;1e-10];
/ mpmath (80 digits), C(2a,a)^2/C(4a,2a) and symmetry at a=25 million.
/ SciPy 1.13.1 hypergeom.cdf is high by 1.06e-9 here.
.tst.assert_approx["large hyper PMF";.dist.dhyper[25000000;100000000;50000000;50000000];0.00015957691096374623;1e-10];
.tst.assert_approx["large hyper CDF";.dist.phyper[25000000;100000000;50000000;50000000];0.5000797884554819;1e-10];
.tst.assert_throws["nbinom shape";{.dist.dnbinom[2;0;0.5]}];
.tst.assert_throws["nbinom probability";{.dist.pnbinom[1;2;0]}];
.tst.assert_throws["geom probability";{.dist.dgeom[1;1.1]}];
.tst.assert_throws["hyper population";{.dist.dhyper[1;0;0;0]}];
.tst.assert_throws["hyper good";{.dist.phyper[1;10;11;2]}];
.tst.assert_throws["hyper sample";{.dist.qhyper[0.5;10;8;10.5]}];
.tst.assert_throws["hyper sample size";{.dist.rhyper[1;10;8;11]}];

discSeed:system "S";
{[tag;args;mean;variance]
  pmf:get `$(".dist.d",tag); cdf:get `$(".dist.p",tag);
  quant:get `$(".dist.q",tag); draw:get `$(".dist.r",tag);
  .tst.assert_equal[tag," empty";pmf . (enlist ()),args;`float$()];
  .tst.assert_equal[tag," empty quantiles";quant . (enlist ()),args;`long$()];
  .tst.assert_equal[tag," no draws";draw . 0,args;`long$()];
  .tst.assert_throws[tag," quantile domain";{[f;a;dummy] f . (enlist 0.2 1.1),a}[quant;args;]];
  .tst.assert_throws[tag," count";{[f;a;dummy] f . -1,a}[draw;args;]];
  {[tag;pmf;cdf;args;v]
    .tst.assert_equal[tag," infinite PMF";pmf . (enlist v),args;0 0f];
    .tst.assert_equal[tag," infinite CDF";cdf . (enlist v),args;0 1f];
   }[tag;pmf;cdf;args;] each (-0w 0w;-0W 0W;-0W 0Wi;-0W 0Wh);
  system "S 109";
  sample:draw . 1024,args;
  .tst.assert[tag," long draws";(7h=type sample) and 1024=count sample];
  .tst.assert_approx[tag," sample mean";avg sample;mean;5f*dev[sample]%sqrt 1024];
  .tst.assert_approx[tag," sample variance";var sample;variance;0.4*variance];
  grid:til 11;
  empirical:{[s;k] avg s<=k}[sample;] each grid;
  .tst.assert_approx[tag," empirical CDF";empirical;cdf . (enlist grid),args;0.07];
  system "S 109";
  .tst.assert_equal[tag," seed";sample;draw . 1024,args];
  system "S 110";
  .tst.assert[tag," different seeds diverge";not sample~draw . 1024,args];
 }'[("nbinom";"geom";"hyper");(2.5 0.5;enlist 0.25;40 10 12);2.5 4 3;(5f;12f;12*0.25*0.75*28%39)];
system "S ",string discSeed;

-1 "\n--- Kolmogorov and Studentized range tails ---";
.tst.assert_approx["Kolmogorov small x";(.dist.pkolmogorov 0.05)%2.4231674791579003e-213;1f;1e-10];
.tst.assert_approx["Kolmogorov large x";(.dist.skolmogorov 15)%7.387766136974512e-196;1f;1e-10];
.tst.assert_equal["Kolmogorov extreme";.dist.pkolmogorov 1e-300 1e300;0 1f];
.tst.assert_equal["Kolmogorov empty";.dist.qkolmogorov ();`float$()];
.tst.assert_throws["Kolmogorov probability";{.dist.qkolmogorov 0.5 1.1}];
.tst.assert_throws["Kolmogorov argument";{.dist.skolmogorov `a}];
{[v]
  .tst.assert_equal["Kolmogorov limits";.dist.pkolmogorov v;0 1f];
  .tst.assert_equal["Kolmogorov SF limits";.dist.skolmogorov v;1 0f];
  .tst.assert_equal["range limits";.dist.ptukey[v;4;20];0 1f];
  .tst.assert_equal["range SF limits";.dist.psturng[v;4;20];1 0f];
  .tst.assert_approx["range infinite df";.dist.ptukey[2;2;last v];0.8427007929497149;1e-10];
  .tst.assert_throws["range infinite groups";{[r;dummy] .dist.ptukey[1;r;3]}[last v;]];
  .tst.assert_throws["nbinom infinite shape";{[n;dummy] .dist.dnbinom[1;n;0.5]}[last v;]];
  .tst.assert_throws["hyper infinite population";{[m;dummy] .dist.dhyper[1;m;3;4]}[last v;]];
 } each (-0w 0w;-0W 0W;-0W 0Wi;-0W 0Wh);
/ For two groups Q = sqrt(2) |T_v|. 80-digit mpmath betainc, erfc and tan
/ avoid SciPy's infinite-df shortcut, SF cancellation and missed Cauchy tail.
.tst.assert_approx["range large finite df";.dist.ptukey[2;2;1e6];0.8427004816191653;1e-10];
.tst.assert_approx["range half df";.dist.psturng[1;2;0.5];0.6831128993256383;1e-10];
.tst.assert_approx["range eighth df";.dist.psturng[1;2;0.125];0.8394848761660677;1e-10];
.tst.assert_approx["range tiny SF";.dist.psturng[12;2;0w]%2.1519736712498913e-17;1f;1e-10];
.tst.assert_approx["range far normal tail";.dist.psturng[24;2;0w]%1.3562611692059042e-64;1f;1e-10];
.tst.assert_approx["range far t tail";.dist.psturng[32;2;1000]%7.248269933346704e-92;1f;1e-10];
/ 65-digit mpmath integral of 3*phi(z)*Phi(z-q)*(2*Phi(z)-Phi(z-q)).
/ SciPy's subtraction from one loses this entire tail.
.tst.assert_approx["range far three-group tail";.dist.psturng[24;3;0w]%4.068783507617713e-64;1f;1e-10];
/ 55-digit mpmath integral of r*phi(z)*(Phi(z)-Phi(z-q))^(r-1).
/ SciPy 1.13.1 loses about 6e-10 at this group count.
rangeLarge:.dist.ptukey[12;100000000;0w];
.tst.assert_approx["range large groups CDF";rangeLarge;0.9580865708774297;1e-10];
.tst.assert_approx["range large groups normalized";rangeLarge+.dist.psturng[12;100000000;0w];1f;1e-10];
/ 55-digit mpmath integration scaled by 1e100. SciPy 1.13.1 gives
/ 2.51657027959 and misses the narrow peak near half the range.
.tst.assert_approx["range extreme lower quantile";.dist.qsturng[1e-100;1000;0w];2.51712427115;1e-6];
.tst.assert_approx["range extreme lower CDF";.dist.ptukey[2.51712427115;1000;0w]%9.999999994673419e-101;1f;1e-10];
.tst.assert_approx["range Cauchy tail";.dist.qsturng[0.9999;2;1];9003.163087524003;1e-6];
.tst.assert_approx["range vector round trip";.dist.ptukey[.dist.qsturng[0.05 0.95;4;20];4;20];0.05 0.95;1e-10];
.tst.assert_equal["range empty";.dist.psturng[();3;3];`float$()];
.tst.assert_throws["range groups";{.dist.ptukey[3;1;20]}];
.tst.assert_throws["range fractional groups";{.dist.qsturng[0.95;2.5;3]}];
.tst.assert_throws["range df";{.dist.psturng[3;4;0]}];
.tst.assert_throws["range probability";{.dist.qsturng[-0.1;4;3]}];
