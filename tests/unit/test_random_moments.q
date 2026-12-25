/ test_random_moments.q -- Moment-matching tests for every .dist.r* generator.
/ Per function, two parameter sets, each asserting sample mean and variance.
/ Fixed seeds make the draws deterministic; tolerance is 5 standard errors:
/   SE(mean) = sqrt(var/N),  SE(var) = var*sqrt((excess_kurtosis+2)/N).
/ Theoretical (mean; var; excess kurtosis) are scipy.stats .stats(moments='mvk').

-1 "\n--- Random Variate Moment Tests ---";

orig_s_rm:system "S";
NM:100000;
SE_MULT:5f;

.tst.moment_case:{[nm;seed;sampler;mvk]
  system "S ",string seed;
  samp:`float$sampler[];
  mm:mvk 0; vv:mvk 1; xk:mvk 2;
  .tst.assert_approx[nm," mean";avg samp;mm;SE_MULT*sqrt vv%NM];
  .tst.assert_approx[nm," var";var samp;vv;SE_MULT*vv*sqrt (xk+2f)%NM]
 };

mc:.tst.moment_case;

mc["rnorm(0,1)";101;{.dist.rnorm[NM;0f;1f]};0 1 0f];
mc["rnorm(5,2)";102;{.dist.rnorm[NM;5f;2f]};5 4 0f];

mc["rchisq df=3";111;{.dist.rchisq[NM;3f]};3 6 4f];
mc["rchisq df=10";112;{.dist.rchisq[NM;10f]};10 20 1.2];
mc["rchisq df=0.4";113;{.dist.rchisq[NM;0.4]};0.4 0.8 30f];
mc["rchisq df=2.5";114;{.dist.rchisq[NM;2.5]};2.5 5 4.8];
mc["rchisq df=10.4";115;{.dist.rchisq[NM;10.4]};10.4 20.8 1.153846153846];

mc["rt df=6";121;{.dist.rt[NM;6f]};0 1.5 3f];
mc["rt df=12";122;{.dist.rt[NM;12f]};0 1.2 0.75];
mc["rt df=10.4";123;{.dist.rt[NM;10.4]};0 1.238095238095 0.9375];

mc["rf(5,20)";131;{.dist.rf[NM;5f;20f]};1.111111111111 0.70987654321 8.791304347826];
mc["rf(10,30)";132;{.dist.rf[NM;10f;30f]};1.071428571429 0.335557299843 4.128229665072];
mc["rf(2.5,10.4)";133;{.dist.rf[NM;2.5;10.4]};1.238095238095 2.088548752834 52.922602168474];

mc["runif(0,1)";141;{.dist.runif[NM;0f;1f]};0.5 0.083333333333 -1.2];
mc["runif(-2,6)";142;{.dist.runif[NM;-2f;6f]};2 5.333333333333 -1.2];

mc["rbeta(2,5)";151;{.dist.rbeta[NM;2f;5f]};0.285714285714 0.025510204082 -0.12];
mc["rbeta(0.5,0.5)";152;{.dist.rbeta[NM;0.5;0.5]};0.5 0.125 -1.5];

mc["rgamma(3,2)";161;{.dist.rgamma[NM;3f;2f]};1.5 0.75 2f];
mc["rgamma(0.5,1)";162;{.dist.rgamma[NM;0.5;1f]};0.5 0.5 12f];

mc["rbinom(20,0.3)";171;{.dist.rbinom[NM;20;0.3]};6 4.2 -0.061904761905];
mc["rbinom(50,0.5)";172;{.dist.rbinom[NM;50;0.5]};25 12.5 -0.04];

mc["rpois(3)";181;{.dist.rpois[NM;3f]};3 3 0.333333333333];
mc["rpois(20)";182;{.dist.rpois[NM;20f]};20 20 0.05];

mc["rexp(2)";191;{.dist.rexp[NM;2f]};0.5 0.25 6f];
mc["rexp(0.5)";192;{.dist.rexp[NM;0.5]};2 4 6f];

/ exp(-lambda) underflows to 0 above lambda ~745, which once capped the draws near 745
system "S 183";
.tst.assert_approx["rpois(1000) mean";avg `float$.dist.rpois[2000;1000f];1000f;5f*sqrt 1000%2000];
system "S ",string orig_s_rm;
