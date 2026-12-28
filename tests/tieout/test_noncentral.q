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
    .tst.assert_approx["q",label;quant . (enlist ncRef`p),a;c`quantile;1e-6];
   }[tag;cdf;quant;] each value ncRef family;
  {[tag;invert;c]
    .tst.assert_approx[tag,"_nc ",-3!-1 _ c;invert . -1 _ c;last c;1e-6];
   }[tag;invert;] each ncRef `$tag,"_nc";
 } each `ncx2`nct`ncf;

/ Boost CDF inversion. nctdtrinc gives 200.000276796 and 193.307273223020.
{[c]
  .tst.assert_approx["nct_nc large nc oracle";.dist.nct_nc . -1 _ c;last c;1e-6];
 } each ncRef`nct_nc_large_nc_oracle;
.tst.assert_approx["nct_nc recovers 200";.dist.nct_nc[200;10;0.4405152083468555];200f;1e-6];
