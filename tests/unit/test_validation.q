/ test_validation.q — Input validation tests
/ Verify that invalid parameters raise 'invalid_arg signals

-1 "\n--- Input Validation Tests ---";

/ Helper to test that a function throws an error with "invalid_arg" in the message
.tst.assert_throws:{[nm;f]
  result:@[{x[]; 0b}; f; {1b}];
  $[result;
    [.tst.pass+:1; -1 "  PASS: ",nm];
    [.tst.fail+:1; .tst.failures,:enlist nm; -1 "  FAIL: ",nm," (expected signal)"]
  ];
 };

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
.tst.assert["qchisq with vector df signals invalid_arg";(@[{.dist.qchisq_scalar[0.5;1 2f];""};::;{x}]) like "invalid_arg:*"];
.tst.assert_throws["rchisq with n=-5"; {.dist.rchisq[-5;1f]}];
.tst.assert["rchisq with n=0W signals invalid_arg";(@[{.dist.rchisq[0W;2f];""};::;{x}]) like "invalid_arg:*"];
.tst.assert_throws["rchisq with df=0"; {.dist.rchisq[5;0f]}];
.tst.assert_throws["rchisq with df=-0.5"; {.dist.rchisq[5;-0.5]}];
.tst.assert_throws["rchisq with df=0w"; {.dist.rchisq[1;0w]}];
.tst.assert_throws["rchisq with df=0W"; {.dist.rchisq[1;0W]}];
.tst.assert_throws["rchisq with n=1.5 (float)"; {.dist.rchisq[1.5;2f]}];
.tst.assert["rchisq with vector n signals invalid_arg";(@[{.dist.rchisq[2 3;2f];""};::;{x}]) like "invalid_arg:*"];
.tst.assert["rchisq with vector df signals invalid_arg";(@[{.dist.rchisq[5;1 2f];""};::;{x}]) like "invalid_arg:*"];

-1 "\nTesting t-distribution validation:";
.tst.assert_throws["dt with df=0"; {.dist.dt[0f;0f]}];
.tst.assert_throws["pt with df=-1"; {.dist.pt[0f;-1f]}];
.tst.assert_throws["qt with p=0"; {.dist.qt[0f;1f]}];
.tst.assert_throws["qt with df=0"; {.dist.qt[0.5;0f]}];
.tst.assert_throws["rt with n=-1"; {.dist.rt[-1;1f]}];
.tst.assert_throws["rt with df=0w"; {.dist.rt[1;0w]}];
.tst.assert_throws["rt with df=0W"; {.dist.rt[1;0W]}];
.tst.assert["rt with vector n signals invalid_arg";(@[{.dist.rt[2 3;2f];""};::;{x}]) like "invalid_arg:*"];
.tst.assert["rt with vector df signals invalid_arg";(@[{.dist.rt[5;1 2f];""};::;{x}]) like "invalid_arg:*"];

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
.tst.assert["rf with vector n signals invalid_arg";(@[{.dist.rf[2 3;2f;2f];""};::;{x}]) like "invalid_arg:*"];
.tst.assert["rf with vector df1 signals invalid_arg";(@[{.dist.rf[5;1 2f;2f];""};::;{x}]) like "invalid_arg:*"];
.tst.assert_throws["rgamma with alpha=0w"; {.dist.rgamma[1;0w;1f]}];
.tst.assert_throws["rgamma with rate=0w"; {.dist.rgamma[1;1f;0w]}];
.tst.assert_throws["rgamma with alpha=0W"; {.dist.rgamma[1;0W;1f]}];
.tst.assert_throws["rgamma with rate=0W"; {.dist.rgamma[1;1f;0W]}];
.tst.assert["rgamma with vector n signals invalid_arg";(@[{.dist.rgamma[2 3;1f;1f];""};::;{x}]) like "invalid_arg:*"];
.tst.assert["rgamma with vector alpha signals invalid_arg";(@[{.dist.rgamma[5;1 2f;1f];""};::;{x}]) like "invalid_arg:*"];

-1 "\nTesting uniform distribution validation:";
.tst.assert_throws["dunif with b=a"; {.dist.dunif[0.5;1f;1f]}];
.tst.assert_throws["punif with b<a"; {.dist.punif[0.5;2f;1f]}];
.tst.assert_throws["qunif with p=-0.1"; {.dist.qunif[-0.1;0f;1f]}];
.tst.assert_throws["qunif with p=1.5"; {.dist.qunif[1.5;0f;1f]}];
.tst.assert_throws["runif with n=-1"; {.dist.runif[-1;0f;1f]}];

-1 "\nTesting .tst.assert_approx harness:";
.tst._check_approx_rejects:{[nm;actual;expected;tol]
  p0:.tst.pass; f0:.tst.fail; fl0:.tst.failures;
  ok:@[{.tst.assert_approx["probe";x 0;x 1;x 2]; 1b};(actual;expected;tol);{0b}];
  rejected:ok and (.tst.pass=p0) and .tst.fail=f0+1;
  .tst.pass:p0; .tst.fail:f0; .tst.failures:fl0;
  .tst.assert[nm;rejected]
 };
.tst._check_approx_rejects["assert_approx rejects null expected";42f;0nf;1e-12];
.tst._check_approx_rejects["assert_approx rejects null tol";42f;42f;0nf];
.tst._check_approx_rejects["assert_approx rejects empty vs scalar";`float$();1f;1e-12];
.tst._check_approx_rejects["assert_approx rejects vector vs scalar";5 5 5f;5f;1e-12];
.tst._check_approx_rejects["assert_approx rejects length mismatch";1 2f;1 2 3f;1e-12];
.tst._check_approx_rejects["assert_approx formats vector failure without error";1 2 3f;1 2 4f;1e-12];
