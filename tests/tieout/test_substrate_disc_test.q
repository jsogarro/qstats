-1 "\n--- Discrete, Kolmogorov and Studentized range tie-outs ---";
discRef:.j.k raze read0 `:tests/reference/substrate_disc_test.json;
{.tst.assert["public .dist.",string x;x in key `.dist]} each `dnbinom`pnbinom`qnbinom`rnbinom`dgeom`pgeom`qgeom`rgeom`dhyper`phyper`qhyper`rhyper`pkolmogorov`skolmogorov`qkolmogorov`ptukey`psturng`qsturng;
{[nm]
  c:discRef[`discrete;nm];
  tag:string nm;
  family:$[tag like "nbinom*";"nbinom";tag like "hyper*";"hyper";"geom"];
  pmf:get `$(".dist.d",family);
  cdf:get `$(".dist.p",family);
  quant:get `$(".dist.q",family);
  args:(enlist c`k),c`args;
  .tst.assert_approx["d",tag;pmf . args;c`pmf;1e-10];
  .tst.assert_approx["p",tag;cdf . args;c`cdf;1e-10];
  .tst.assert_equal["q",tag;quant . (enlist discRef`p),c`args;`long$c`quantile];
 } each key discRef`discrete;

{[c]
  .tst.assert_approx["pkolmogorov";.dist.pkolmogorov c`x;c`cdf;1e-10];
  .tst.assert_approx["skolmogorov";.dist.skolmogorov c`x;c`sf;1e-10];
  .tst.assert_approx["qkolmogorov";.dist.qkolmogorov c`p;c`quantile;1e-6];
 } discRef`kolmogorov;

{[c]
  r:c`r; v:$[null c`v;0w;c`v];
  .tst.assert_approx["ptukey r=",string r;.dist.ptukey[c`q;r;v];c`cdf;1e-10];
  .tst.assert_approx["psturng r=",string r;.dist.psturng[c`q;r;v];c`sf;1e-10];
  .tst.assert_approx["qsturng r=",string r;.dist.qsturng[c`p;r;v];c`quantile;1e-6];
 } each value discRef`ranges;
