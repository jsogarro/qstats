/ test_validation.q — Input validation tests
/ Verify that invalid parameters raise 'invalid_arg signals

-1 "\n--- Input Validation Tests ---";

-1 "\nTesting normal distribution validation:";
.tst.assert_throws["dnorm with sigma=0"; {.dist.dnorm[0f;0f;0f]}];
.tst.assert_throws["pnorm with sigma=-1"; {.dist.pnorm[0f;0f;-1f]}];
.tst.assert_throws["qnorm with p=0"; {.dist.qnorm[0f;0f;1f]}];
.tst.assert_throws["qnorm with p=1"; {.dist.qnorm[1f;0f;1f]}];
.tst.assert_throws["qnorm with p=-0.1"; {.dist.qnorm[-0.1;0f;1f]}];
.tst.assert_throws["qnorm with p=1.5"; {.dist.qnorm[1.5;0f;1f]}];
.tst.assert_throws["rnorm with n=-1"; {.dist.rnorm[-1;0f;1f]}];
.tst.assert_throws["rnorm with n=0.5 (float)"; {.dist.rnorm[0.5;0f;1f]}];

-1 "\nTesting chi-squared distribution validation:";
.tst.assert_throws["dchisq with df=0"; {.dist.dchisq[1f;0f]}];
.tst.assert_throws["pchisq with df=-1"; {.dist.pchisq[1f;-1f]}];
.tst.assert_throws["qchisq with p=0"; {.dist.qchisq[0f;1f]}];
.tst.assert_throws["qchisq with df=0"; {.dist.qchisq[0.5;0f]}];
.tst.assert_throws["qchisq with df=0w"; {.dist.qchisq[0.5;0w]}];
.tst.assert_throws["qchisq with df=0W"; {.dist.qchisq[0.5;0W]}];
.tst.assert_throws["qchisq with vector df"; {.dist.qchisq_scalar[0.5;1 2f]}];
.tst.assert_throws["rchisq with n=-5"; {.dist.rchisq[-5;1f]}];
.tst.assert_throws["rchisq with n=0W"; {.dist.rchisq[0W;2f]}];
.tst.assert_throws["rchisq with df=0"; {.dist.rchisq[5;0f]}];
.tst.assert_throws["rchisq with df=-0.5"; {.dist.rchisq[5;-0.5]}];
.tst.assert_throws["rchisq with df=0w"; {.dist.rchisq[1;0w]}];
.tst.assert_throws["rchisq with df=0W"; {.dist.rchisq[1;0W]}];
.tst.assert_throws["rchisq with n=1.5 (float)"; {.dist.rchisq[1.5;2f]}];
.tst.assert_throws["rchisq with vector n"; {.dist.rchisq[2 3;2f]}];
.tst.assert_throws["rchisq with vector df"; {.dist.rchisq[5;1 2f]}];

-1 "\nTesting t-distribution validation:";
.tst.assert_throws["dt with df=0"; {.dist.dt[0f;0f]}];
.tst.assert_throws["pt with df=-1"; {.dist.pt[0f;-1f]}];
.tst.assert_throws["qt with p=0"; {.dist.qt[0f;1f]}];
.tst.assert_throws["qt with df=0"; {.dist.qt[0.5;0f]}];
.tst.assert_throws["rt with n=-1"; {.dist.rt[-1;1f]}];
.tst.assert_throws["rt with df=0w"; {.dist.rt[1;0w]}];
.tst.assert_throws["rt with df=0W"; {.dist.rt[1;0W]}];
.tst.assert_throws["rt with vector n"; {.dist.rt[2 3;2f]}];
.tst.assert_throws["rt with vector df"; {.dist.rt[5;1 2f]}];

-1 "\nTesting F-distribution validation:";
.tst.assert_throws["df with df1=0"; {.dist.df[1f;0f;1f]}];
.tst.assert_throws["pf with df2=0"; {.dist.pf[1f;1f;0f]}];
.tst.assert_throws["qf with p=0"; {.dist.qf[0f;1f;1f]}];
.tst.assert_throws["qf with df1=0"; {.dist.qf[0.5;0f;1f]}];
.tst.assert_throws["rf with n=-1"; {.dist.rf[-1;1f;1f]}];
.tst.assert_throws["rf with df1=0w"; {.dist.rf[1;0w;2f]}];
.tst.assert_throws["rf with df2=0w"; {.dist.rf[1;2f;0w]}];
.tst.assert_throws["rf with df1=0W"; {.dist.rf[1;0W;2f]}];
.tst.assert_throws["rf with df2=0W"; {.dist.rf[1;2f;0W]}];
.tst.assert_throws["rf with vector n"; {.dist.rf[2 3;2f;2f]}];
.tst.assert_throws["rf with vector df1"; {.dist.rf[5;1 2f;2f]}];
.tst.assert_throws["rgamma with alpha=0w"; {.dist.rgamma[1;0w;1f]}];
.tst.assert_throws["rgamma with rate=0w"; {.dist.rgamma[1;1f;0w]}];
.tst.assert_throws["rgamma with alpha=0W"; {.dist.rgamma[1;0W;1f]}];
.tst.assert_throws["rgamma with rate=0W"; {.dist.rgamma[1;1f;0W]}];
.tst.assert_throws["rgamma with vector n"; {.dist.rgamma[2 3;1f;1f]}];
.tst.assert_throws["rgamma with vector alpha"; {.dist.rgamma[5;1 2f;1f]}];

-1 "\nTesting uniform distribution validation:";
.tst.assert_throws["dunif with b=a"; {.dist.dunif[0.5;1f;1f]}];
.tst.assert_throws["punif with b<a"; {.dist.punif[0.5;2f;1f]}];
.tst.assert_throws["qunif with p=-0.1"; {.dist.qunif[-0.1;0f;1f]}];
.tst.assert_throws["qunif with p=1.5"; {.dist.qunif[1.5;0f;1f]}];
.tst.assert_throws["runif with n=-1"; {.dist.runif[-1;0f;1f]}];

-1 "\nTesting .tst.assert_approx and .tst.assert_throws harness:";
.tst.assert["assert_approx rejects null actual";not .tst._approx_ok[0nf;42f;1e-12]];
.tst.assert["assert_approx rejects null expected";not .tst._approx_ok[42f;0nf;1e-12]];
.tst.assert["assert_approx rejects null tol";not .tst._approx_ok[42f;42f;0nf]];
.tst.assert["assert_approx rejects negative tol";not .tst._approx_ok[5f;5f;-1f]];
.tst.assert["assert_approx rejects negative tol on fuzzy match";not .tst._approx_ok[5f;5f+1e-15;-1e-12]];
.tst.assert["assert_approx rejects infinite tol";not .tst._approx_ok[1f;1e100;0wf]];
.tst.assert["assert_approx rejects sub-1e-14 diff exceeding tol";not .tst._approx_ok[1f;1f+5e-15;1e-15]];
.tst.assert["assert_approx rejects 0W vs finite float";not .tst._approx_ok[0W;9.223372036854776e18;1e-12]];
.tst.assert["assert_approx accepts 0W vs 0w";.tst._approx_ok[0W;0w;1e-12]];
.tst.assert["assert_approx rejects empty vs scalar";not .tst._approx_ok[`float$();1f;1e-12]];
.tst.assert["assert_approx rejects vector vs scalar";not .tst._approx_ok[5 5 5f;5f;1e-12]];
.tst.assert["assert_approx rejects length mismatch";not .tst._approx_ok[1 2f;1 2 3f;1e-12]];
.tst.assert["assert_approx rejects 2x2 vs 2x3 matrices";not .tst._approx_ok[(1 2f;3 4f);(1 2 3f;4 5 6f);1e-12]];
.tst.assert["assert_approx accepts matching 2x2 matrices";.tst._approx_ok[(1 2f;3 4f);(1 2f;3 4f);1e-12]];
.tst.assert["assert_approx rejects vector tol";not .tst._approx_ok[1 2f;1 2f;1e-12 1e-12]];
.tst.assert["assert_approx rejects string inputs";not .tst._approx_ok["abc";"abc";1e-12]];
.tst.assert["assert_throws accepts invalid_arg signal";.tst._throws_ok[{.dist.dnorm[0f;0f;0f]}]];
.tst.assert["assert_throws rejects raw type error";not .tst._throws_ok[{1+`a}]];
.tst.assert["assert_throws rejects undefined symbol typo";not .tst._throws_ok[{.dist.nonexistent_fn[1;0w]}]];
.tst.assert["assert_throws rejects non-throwing call";not .tst._throws_ok[{1+1}]];
