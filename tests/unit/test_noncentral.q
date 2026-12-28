-1 "\n--- Noncentral tails, limits and validation ---";
/ 80-digit mpmath normal interval P(-1 < Z+20 < 1). SciPy 1.13.1 returns zero.
.tst.assert_approx["ncx2 tiny left tail";.dist.pncx2[1;1;400]%8.527223952630976e-81;1f;1e-10];
/ 70-digit mpmath integral of Phi(x sqrt(u/(df/2))-nc) against Gamma(df/2,1).
/ SciPy 1.13.1 returns zero and 2.6645352591e-15 respectively.
.tst.assert_approx["nct opposite tail";.dist.pnct[-1;100;10]%2.6438025386844654e-28;1f;1e-10];
.tst.assert_approx["nct negative x";.dist.pnct[-3;10;6]%2.6289263626081504e-15;1f;1e-10];
.tst.assert_approx["nct opposite tail inverse";.dist.nct_nc[-1;100;2.6438025386844654e-28];10f;1e-6];
/ 45-digit mpmath inversion of the Poisson-weighted upper gamma and beta tails.
/ SciPy 1.13.1 ppf gives 138.5841099 and 58.3660735, unlike isf.
.tst.assert_approx["ncx2 upper quantile";.dist.qncx2[1f-1e-12;5;20];138.5848630100234;1e-6];
.tst.assert_approx["ncf upper quantile";.dist.qncf[1f-1e-12;4;40;5];58.36622412345845;1e-6];
.tst.assert_approx["nct upper quantile";.dist.qnct[1f-1e-12;10;2];70.77575818326774;1e-6];
/ For df2=2 the CDF is y^(df1/2) exp(-nc (1-y)/2), y=df1*x/(df1*x+2).
/ 80-digit mpmath inversion gives 274.63518, SciPy ncfdtrinc gives 274.47481.
.tst.assert_approx["ncf_nc exact beta case";.dist.ncf_nc[100;4;2;0.5];274.6351832102226;1e-6];
.tst.assert_approx["nct sign reflection";.dist.pnct[-200;10;-200];1f-.dist.pnct[200;10;200];1e-10];
.tst.assert_approx["nct zero";.dist.pnct[0;10;2];.dist.pnorm[-2;0;1];1e-10];
.tst.assert_approx["ncx2 lower quantile";.dist.qncx2[1e-12;5;20];0.002794593346173;1e-6];
.tst.assert_equal["ncx2 outside support";.dist.pncx2[-1 0;3;1];0 0f];
.tst.assert_equal["ncf outside support";.dist.pncf[-1 0;3;5;1];0 0f];
.tst.assert_equal["ncx2_nc boundary";.dist.ncx2_nc[1;4;0.8];0f];
.tst.assert_equal["ncf_nc boundary";.dist.ncf_nc[1;4;10;0.8];0f];
.tst.assert_equal["ncx2_nc rounded boundary";.dist.ncx2_nc[80;5;.dist.pncx2[80;5;0]];0f];
.tst.assert_equal["ncf_nc rounded boundary";.dist.ncf_nc[180;5;20;.dist.pncf[180;5;20;0]];0f];
{[v]
  .tst.assert_equal["ncx2 limits";.dist.pncx2[v;3;5];0 1f];
  .tst.assert_equal["nct limits";.dist.pnct[v;3;5];0 1f];
  .tst.assert_equal["ncf limits";.dist.pncf[v;3;5;4];0 1f];
  .tst.assert_throws["ncx2 infinite nc";{[x;dummy] .dist.pncx2[1;2;x]}[last v;]];
  .tst.assert_throws["nct infinite df";{[x;dummy] .dist.qnct[0.5;x;1]}[last v;]];
  .tst.assert_throws["ncf infinite df2";{[x;dummy] .dist.ncf_nc[1;3;x;0.5]}[last v;]];
  .tst.assert_throws["nct_nc infinite x";{[x;dummy] .dist.nct_nc[x;3;0.5]}[first v;]];
 } each (-0w 0w;-0W 0W;-0W 0Wi;-0W 0Wh);
.tst.assert_equal["nct huge x";.dist.pnct[-1e300 1e300;5;2];0 1f];
.tst.assert_equal["ncf huge x";.dist.pncf[1e308;5;10;2];1f];
.tst.assert_equal["ncx2 null";.dist.pncx2[0n;2;1];0n];
.tst.assert_equal["ncf empty";.dist.pncf[();3;4;5];`float$()];
.tst.assert_equal["nct empty";.dist.qnct[();3;5];`float$()];
.tst.assert_throws["ncx2 negative nc";{.dist.pncx2[1;2;-1]}];
.tst.assert_throws["ncf negative nc";{.dist.qncf[0.5;2;4;-1]}];
.tst.assert_throws["nct null nc";{.dist.pnct[1;2;0n]}];
.tst.assert_throws["ncf df1";{.dist.pncf[1;0;4;1]}];
.tst.assert_throws["ncx2 df";{.dist.ncx2_nc[1;0;0.1]}];
.tst.assert_throws["nct bad x";{.dist.pnct[`x;2;1]}];
.tst.assert_throws["ncx2 bad p";{.dist.qncx2[0.5 1;2;1]}];
.tst.assert_throws["ncf_nc bad p";{.dist.ncf_nc[1;2;3;0]}];
.tst.assert_throws["nct_nc bad p";{.dist.nct_nc[1;2;1.1]}];
