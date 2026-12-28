-1 "\n--- Noncentral chi-squared, t and F tie-outs ---";
ncRef:.j.k raze read0 `:tests/reference/noncentral.json;
{.tst.assert["public .dist.",string x;x in key `.dist]} each `pncx2`qncx2`ncx2_nc`pnct`qnct`nct_nc`pncf`qncf`ncf_nc;
{[family]
  tag:string family;
  cdf:get `$(".dist.p",tag);
  quant:get `$(".dist.q",tag);
  invert:get `$(".dist.",tag,"_nc");
  {[tag;cdf;quant;c]
    a:c`args;
    tol:$[100<=abs last a;1e-9;1e-10];
    label:tag," ",-3!a;
    .tst.assert_approx["p",label;cdf . (enlist c`x),a;c`cdf;tol];
    q:quant . (enlist ncRef`p),a;
    .tst.assert_approx["q",label;q;c`quantile;1e-6];
    if[not tag~"nct";
      .tst.assert["positive q",label;all q>0f];
      .tst.assert_approx["relative q",label;q%c`quantile;count[q]#1f;1e-6]];
    .tst.assert_approx["round trip ",label;cdf . (enlist q),a;ncRef`p;tol];
   }[tag;cdf;quant;] each value ncRef family;
  {[tag;cdf;c]
    .tst.assert_approx["p",tag," edge ",-3!-1 _ c;cdf . -1 _ c;last c;1e-10];
   }[tag;cdf;] each ncRef[`edge_cdf;family];
  {[tag;cdf;quant;c]
    label:tag," edge ",-3!-1 _ c;
    q:.[quant;-1 _ c;{0n}];
    .tst.assert_approx["relative q",label;q%last c;1f;1e-6];
    .tst.assert_approx["round trip ",label;cdf . q,1 _ -1 _ c;first c;1e-10];
   }[tag;cdf;quant;] each ncRef[`edge_quantile;family];
  {[tag;invert;c]
    .tst.assert_approx[tag,"_nc ",-3!-1 _ c;invert . -1 _ c;last c;1e-6];
   }[tag;invert;] each ncRef `$tag,"_nc";
 } each `ncx2`nct`ncf;

{[c]
  (x;df;p;nc):c;
  .tst.assert_approx["pnct reflected tail";.dist.pnct[x;df;-200]%p;1f;1e-9];
  .tst.assert_approx["qnct reflected tail";.dist.qnct[p;df;-200];x;1e-6];
  .tst.assert_approx["nct_nc reflected tail";.dist.nct_nc[x;df;p];nc;1e-6];
 } ncRef`reflected_nct;

/ Boost CDF inversion. nctdtrinc gives 200.000276796 and 193.307273223020.
{[c]
  .tst.assert_approx["nct_nc large nc oracle";.dist.nct_nc . -1 _ c;last c;1e-6];
 } each ncRef`nct_nc_large_nc_oracle;
.tst.assert_approx["nct_nc recovers 200";.dist.nct_nc[200;10;0.4405152083468555];200f;1e-6];
