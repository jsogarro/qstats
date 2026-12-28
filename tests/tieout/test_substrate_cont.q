-1 "\n--- Special functions and continuous distribution tie-outs ---";
contRef:.j.k raze read0 `:tests/reference/substrate_cont.json;

{[nm]
  c:contRef[`special;nm];
  fn:get `$(".special.",string nm);
  .tst.assert_approx[string nm;fn c`x;c`y;1e-10];
 } each key contRef`special;
{[c]
  tail:where (c[`x]< -10f) and c[`y]>0f;
  .tst.assert_approx["expit relative tail";(.special.expit c[`x;tail])%c[`y;tail];count[tail]#1f;1e-10];
 } contRef[`special;`expit];
{[c]
  .tst.assert_approx["polygamma ",string c`n;.special.polygamma[`long$c`n;c`x];c`y;1e-10];
 } each value contRef`poly;
.tst.assert_approx["logsumexp";.special.logsumexp contRef[`special;`expit;`x];contRef`lse;1e-10];
.tst.assert_approx["lchoose";.special.lchoose[contRef[`choose;`n];contRef[`choose;`k]];contRef[`choose;`y];1e-10];

{[nm]
  c:contRef[`families;nm]; a:c`a; b:c`b;
  ig:(string nm) like "invgauss*";
  family:$[ig;"invgauss";string nm];
  pdf:get `$(".dist.d",family);
  cdf:get `$(".dist.p",family);
  quant:get `$(".dist.q",family);
  .tst.assert_approx["d",string nm;pdf[contRef`x;a;b];c`pdf;1e-10];
  .tst.assert_approx["p",string nm;cdf[contRef`x;a;b];c`cdf;1e-10];
  .tst.assert_approx["q",string nm;quant[contRef`p;a;b];c`quantile;$[ig;1e-6;1e-10]];
 } each key contRef`families;

mvRef:contRef`mvn;
.tst.assert_approx["dmvnorm rows";.dist.dmvnorm[mvRef`x;mvRef`mu;mvRef`sigma];mvRef`pdf;1e-10];
.tst.assert_approx["ldmvnorm rows";.dist.ldmvnorm[mvRef`x;mvRef`mu;mvRef`sigma];mvRef`logpdf;1e-10];
.tst.assert_approx["dmvnorm vector";.dist.dmvnorm[first mvRef`x;mvRef`mu;mvRef`sigma];first mvRef`pdf;1e-10];
.tst.assert_approx["ldmvnorm vector";.dist.ldmvnorm[last mvRef`x;mvRef`mu;mvRef`sigma];last mvRef`logpdf;1e-10];
