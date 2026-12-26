/ test_dist_extra_validation.q -- Signal traps for Wave 7 distributions.

-1 "\n--- Additional Distributions Validation ---";

.tst.assert_throws["dbeta with alpha<=0";{.dist.dbeta[0.5;0f;1f]}];
.tst.assert_throws["dbeta with beta<=0";{.dist.dbeta[0.5;1f;-1f]}];
.tst.assert_throws["qbeta with p<=0";{.dist.qbeta_scalar[0f;1f;1f]}];
.tst.assert_throws["qbeta with p>=1";{.dist.qbeta_scalar[1f;1f;1f]}];
.tst.assert_throws["rbeta with n<0";{.dist.rbeta[-1;1f;1f]}];

.tst.assert_throws["dgamma with alpha<=0";{.dist.dgamma[1f;0f;1f]}];
.tst.assert_throws["qgamma with p<=0";{.dist.qgamma_scalar[0f;1f;1f]}];

.tst.assert_equal["dbinom with n<0";.tst._throws_msg {.dist.dbinom[1f;-1;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with non-integer n";.tst._throws_msg {.dist.dbinom[1f;2.5;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with non-integer large n (1e14+0.5)";.tst._throws_msg {.dist.dbinom[1f;100000000000000.5;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=0n";.tst._throws_msg {.dist.dbinom[1f;0n;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=0w";.tst._throws_msg {.dist.dbinom[1f;0w;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=-0w";.tst._throws_msg {.dist.dbinom[1f;-0w;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=0W";.tst._throws_msg {.dist.dbinom[1f;0W;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=-0W";.tst._throws_msg {.dist.dbinom[1f;-0W;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=0Wi";.tst._throws_msg {.dist.dbinom[1f;0Wi;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=0Wh";.tst._throws_msg {.dist.dbinom[1f;0Wh;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with n=0b";.tst._throws_msg {.dist.dbinom[1f;0b;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with vector n";.tst._throws_msg {.dist.dbinom[1f;5 10;0.5]};"invalid_arg: n must be a finite non-negative integer"];
.tst.assert_equal["dbinom with p<0";.tst._throws_msg {.dist.dbinom[1f;10;-0.1]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with p>1";.tst._throws_msg {.dist.dbinom[1f;10;1.1]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with p=1+5e-15";.tst._throws_msg {.dist.dbinom[1f;10;1f+5e-15]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with p=0n";.tst._throws_msg {.dist.dbinom[1f;10;0n]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with p=0w";.tst._throws_msg {.dist.dbinom[1f;10;0w]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with p=0W";.tst._throws_msg {.dist.dbinom[1f;10;0W]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with p=0b";.tst._throws_msg {.dist.dbinom[1f;10;0b]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with vector p";.tst._throws_msg {.dist.dbinom[1f;10;0.2 0.5]};"invalid_arg: p must be in [0, 1]"];
.tst.assert_equal["dbinom with string k";.tst._throws_msg {.dist.dbinom["abc";100;0.97]};"invalid_arg: k must be a numeric scalar or 1-D numeric vector"];
.tst.assert_equal["dbinom with boolean k";.tst._throws_msg {.dist.dbinom[0b;10;0.5]};"invalid_arg: k must be a numeric scalar or 1-D numeric vector"];
.tst.assert_equal["dbinom with symbol k";.tst._throws_msg {.dist.dbinom[`a;10;0.5]};"invalid_arg: k must be a numeric scalar or 1-D numeric vector"];
.tst.assert_equal["dbinom with (::) k";.tst._throws_msg {.dist.dbinom[(::);10;0.5]};"invalid_arg: k must be a numeric scalar or 1-D numeric vector"];
.tst.assert_equal["dbinom with 2-D matrix k";.tst._throws_msg {.dist.dbinom[(1 2;3 4);10;0.5]};"invalid_arg: k must be a numeric scalar or 1-D numeric vector"];

.tst.assert_throws["dpois with lambda<=0";{.dist.dpois[1f;0f]}];

.tst.assert_throws["dexp with rate<=0";{.dist.dexp[1f;0f]}];
.tst.assert_throws["qexp with p>=1";{.dist.qexp[1f;1f]}];

/ Sanity checks on small known values
.tst.assert_approx["dbeta(0.5;1;1) = 1 (uniform)";.dist.dbeta[0.5;1f;1f];1f;1e-12];
.tst.assert_approx["pbeta(0.5;1;1) = 0.5";first .dist.pbeta[enlist 0.5;1f;1f];0.5;1e-12];
.tst.assert_approx["dexp(0;1) = 1";.dist.dexp[0f;1f];1f;1e-12];
.tst.assert_approx["pexp(infinity;1) ~ 1";.dist.pexp[100f;1f];1f;1e-12];
.tst.assert_approx["qexp(0.5;1) = log(2)";first .dist.qexp[enlist 0.5;1f];log 2f;1e-12];
.tst.assert_equal["dpois(0;1) = exp(-1)";.dist.dpois[0f;1f];exp -1f];
.tst.assert_equal["qbinom(1;10;0.5) = 10";first .dist.qbinom[enlist 1f;10;0.5];10];
