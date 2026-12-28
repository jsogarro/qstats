-1 "\n--- Special functions and continuous distribution properties ---";
.tst.assert_equal["expit extreme";.special.expit -1000 0 1000;0 0.5 1];
.tst.assert_equal["logit endpoints";.special.logit 0 1;-0w 0w];
.tst.assert_equal["log1p endpoint";.special.log1p -1;-0w];
.tst.assert_equal["log1p tiny";.special.log1p 1e-20;1e-20];
.tst.assert_equal["expm1 tiny";.special.expm1 -1e-20;-1e-20];
.tst.assert_equal["logsumexp empty";.special.logsumexp ();-0w];
.tst.assert_equal["logsumexp negative infinities";.special.logsumexp -0w -0w;-0w];
.tst.assert_equal["logsumexp positive infinity";.special.logsumexp 0w 0f;0w];
{[v]
  .tst.assert_equal["logsumexp integer infinity";.special.logsumexp v;0w];
  .tst.assert_equal["logsumexp negative integer infinity";.special.logsumexp neg first v;-0w];
  .tst.assert_equal["log1p integer infinity";.special.log1p first v;0w];
 } each (0W 1;0W 1i;0W 1h);
.tst.assert_approx["logsumexp shift";.special.logsumexp -900 -900;(log 2f)-900f;1e-10];
.tst.assert_approx["lchoose symmetry";.special.lchoose[1000000;999999];log 1e6;1e-10];
.tst.assert_equal["polygamma empty";.special.polygamma[2;()];`float$()];
/ mpmath at 90 digits, evaluating -n! zeta(n+1,1-x) after symmetric cancellation.
.tst.assert_approx["polygamma 40 half-integers";.special.polygamma[40;-0.5 -1.5]%-4.919301571242758e40 -3.945528236109492e31;1 1f;1e-10];
.tst.assert_approx["polygamma 170 half-integers";.special.polygamma[170;-0.5 -1.5]%-5.612762894906297e276 -6.501903386474074e238;1 1f;1e-10];
.tst.assert_throws["polygamma negative order";{.special.polygamma[-1;2]}];
.tst.assert_throws["polygamma fractional order";{.special.polygamma[1.5;2]}];
.tst.assert_throws["digamma pole";{.special.digamma -2}];
.tst.assert_approx["digamma near zero";(.special.digamma -1e-20)%1e20;1f;1e-10];
.tst.assert_approx["trigamma near zero";(.special.trigamma -1e-20)%1e40;1f;1e-10];
.tst.assert_approx["polygamma near zero";.special.polygamma[2;-1e-20]%2e60;1f;1e-10];
.tst.assert_throws["trigamma pole";{.special.trigamma 0}];
.tst.assert_throws["log1p domain";{.special.log1p -2}];
.tst.assert_throws["logit domain";{.special.logit 0.1 1.1}];
.tst.assert_throws["lchoose range";{.special.lchoose[4;5]}];
.tst.assert_throws["lchoose fractional";{.special.lchoose[4;2.1]}];
.tst.assert_throws["logsumexp matrix";{.special.logsumexp (1 2;3 4)}];

.tst.assert_equal["Weibull density at zero";.dist.dweibull[0;0.5;2];0w];
.tst.assert_equal["Weibull exponential case";.dist.dweibull[0;1;2];0.5];
.tst.assert_equal["Weibull shape below one";.dist.dweibull[0;1f-1e-14;2];0w];
.tst.assert_equal["Weibull shape above one";.dist.dweibull[0;1f+1e-14;2];0f];
.tst.assert_approx["Weibull tiny ratio";.dist.dweibull[1e-200;1;1e200]%1e-200;1f;1e-10];
.tst.assert_equal["Weibull huge ratio";.dist.dweibull[1e200;1;1e-200];0f];
.tst.assert_equal["Gumbel far left";.dist.dgumbel[-1000;0;1];0f];
.tst.assert_equal["lognormal negative";.dist.plnorm[-1;0;1];0f];
.tst.assert_approx["inverse Gaussian tails";.dist.pinvgauss[.dist.qinvgauss[1e-8 0.99999999;2;0.02];2;0.02];1e-8 0.99999999;1e-10];
.tst.assert_throws["inverse Gaussian mean";{.dist.dinvgauss[1;0;1]}];
.tst.assert_equal["inverse Gaussian CDF at concentrated mean";.dist.pinvgauss[1e-155;1e-155;1e155];0.5];
.tst.assert_approx["inverse Gaussian density at concentrated mean";.dist.dinvgauss[1e-100;1e-100;1e210]%3.989422804014327e254;1f;1e-10];
/ SciPy's inverse Gaussian ppf loses precision here. References solve the
/ erfc survival equation with 90-digit mpmath using the binary64 inputs.
.tst.assert_approx["inverse Gaussian upper quantile";.dist.qinvgauss[0.999999999999;2;1e-12]%304779504747.4798;1f;1e-10];
.tst.assert_approx["inverse Gaussian tiny shape quantile";.dist.qinvgauss[0.9999999999;2;1e-16]%6366.190304002466;1f;1e-10];
.tst.assert_throws["Weibull shape";{.dist.pweibull[1;-1;1]}];
.tst.assert_throws["nonfinite location";{.dist.qlogis[0.5;0w;1]}];

{[nm]
  f:get `$(".dist.",string nm);
  .tst.assert_approx[string[nm]," integer location";f[9007199254740992;9007199254740993;1];f[-1;0;1];1e-10];
 } each `dlogis`plogis`dcauchy`pcauchy`dlaplace`plaplace`dgumbel`pgumbel;

contSeed:system "S";
system "S 208";
{[m;l]
  sample:.dist.rinvgauss[128;m;l];
  .tst.assert["inverse Gaussian positive draws at mean ",string m;all (sample>0f) and sample<0w];
 }'[1e160 1e200;1 1e-150];
{[nm]
  tag:string nm;
  pdf:get `$(".dist.d",tag); cdf:get `$(".dist.p",tag);
  quant:get `$(".dist.q",tag); draw:get `$(".dist.r",tag);
  .tst.assert_equal[tag," empty";pdf[();2;3];`float$()];
  .tst.assert_equal[tag," zero draws";draw[0;2;3];`float$()];
  .tst.assert_equal[tag," infinite limits";cdf[-0w 0w;2;3];0 1f];
  .tst.assert_equal[tag," density limits";pdf[-0w 0w;2;3];0 0f];
  .tst.assert_approx[tag," scalar round trip";cdf[quant[0.25;2;3];2;3];0.25;1e-10];
  .tst.assert_throws[tag," scale";{[f;dummy] f[1;2;0]}[pdf;]];
  .tst.assert_throws[tag," probability";{[f;dummy] f[0.5 1;2;3]}[quant;]];
  .tst.assert_throws[tag," count";{[f;dummy] f[-1;2;3]}[draw;]];
  / Two-sided KS statistic with a DKW bound of 2 exp(-18).
  n:4096;
  system "S 208";
  sample:draw[n;1.5;0.75];
  .tst.assert_equal[tag," sample shape";.tst._shape sample;enlist n];
  system "S 208";
  .tst.assert_equal[tag," same seed";sample;draw[n;1.5;0.75]];
  system "S 209";
  .tst.assert[tag," different seeds";not sample~draw[n;1.5;0.75]];
  / Uniform scores give even Cauchy draws finite variance for lag-one correlation.
  u:cdf[sample;1.5;0.75];
  rho:(-1 _ u) cor 1 _ u;
  .tst.assert[tag," lag-one correlation";(not null rho) and abs[rho]<5f%sqrt n];
  u:asc u;
  delta:u-(til n)%n;
  .tst.assert[tag," KS";(all not null u) and ((max delta)|((1f%n)-min delta))<3f%sqrt n];
 } each `logis`cauchy`lnorm`weibull`laplace`invgauss`gumbel;

contMu:1 -2f;
.tst.assert_approx["MVN finite large log density";.dist.ldmvnorm[enlist 1.5e154;enlist 0f;enlist enlist 1f]%-1.125e308;1f;1e-10];
contCov:(2 0.7;0.7 1);
contDraw:.dist.rmvnorm[20000;contMu;contCov];
.tst.assert_equal["MVN shape";.tst._shape contDraw;20000 2];
.tst.assert_approx["MVN mean";avg contDraw;contMu;0.055];
.tst.assert_approx["MVN covariance";{x cov/:flip contDraw} each flip contDraw;contCov;0.11];
.tst.assert_equal["MVN zero draws";.dist.rmvnorm[0;contMu;contCov];()];
.tst.assert_equal["MVN singleton shape";.tst._shape .dist.rmvnorm[1;enlist 1f;enlist enlist 2f];1 1];
.tst.assert_approx["MVN one dimension";.dist.dmvnorm[enlist 2f;enlist 1f;enlist enlist 4f];.dist.dnorm[2;1;2];1e-10];
.tst.assert_throws["MVN dimension";{.dist.dmvnorm[1 2 3;contMu;contCov]}];
.tst.assert_throws["MVN invalid covariance";{.dist.ldmvnorm[1 2;contMu;(1 2;2 1)]}];
.tst.assert_throws["MVN mean length";{.dist.rmvnorm[3;enlist 1;contCov]}];
.tst.assert_throws["MVN nonfinite mean";{.dist.rmvnorm[3;0 0w;contCov]}];
.tst.assert_throws["MVN count";{.dist.rmvnorm[1.5;contMu;contCov]}];
system "S ",string contSeed;
