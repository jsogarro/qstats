/ Secondary optimiser tie-outs reuse the Rosenbrock and logistic functions in test_opt_core.q.
-1 "\n--- Secondary Multivariate Optimisers Tie-Out Tests ---";

extra:.j.k raze read0 `:tests/reference/opt_extra.json;
.tst._extra_check:{[label;prob;f;g;h]
  x0:`float$prob`x0;
  methods:prob`methods;
  r:.opt.cg[f;g;x0;enlist[`gtol]!enlist 1e-8];
  .tst._chk_opt_res[label," cg";r;methods[`cg;`x];methods[`cg;`fval];1e-6;1e-8];
  r:.opt.ncg[f;g;h;x0;enlist[`avextol]!enlist 1e-10];
  .tst._chk_opt_res[label," ncg";r;methods[`ncg;`x];methods[`ncg;`fval];1e-6;1e-8];
  r:.opt.powell[f;x0;`xtol`ftol!1e-9 1e-12];
  .tst._chk_opt_res[label," powell";r;methods[`powell;`x];methods[`powell;`fval];1e-5;1e-8];
  r:.opt.fit[f;x0;`method`min_method`score`gtol!(`minimize;`cg;g;1e-8)];
  .tst._chk_opt_res[label," minimize cg";r;methods[`minimize;`x];methods[`minimize;`fval];1e-6;1e-8];
 };

.tst._extra_check["rosen";extra`rosenbrock;f_rb;g_rb;h_rb];
.tst._extra_check["logit4d";extra`logit_4d;f_lg;g_lg;h_lg];
exq:extra`quadratic;
exA:"f"$exq`A;
exCenter:`float$exq`center;
exF:{d:x-exCenter;0.5*sum d*exA mmu d};
exG:{exA mmu x-exCenter};
exH:{[x] exA};
.tst._extra_check["coupled quadratic";exq;exF;exG;exH];

exBasin:{sum (x*x)+2f*sin 5f*x};
exBasinSeed:system "S";
{[c]
  system "S 202605";
  x0:`float$c`x0;
  label:"basinhopping ",string[count x0],"D";
  r:.opt.basinhopping[exBasin;x0;`niter`stepsize`T!(60;1.5;1f)];
  .tst._chk_opt_res[label;r;c`x;c`fval;1e-5;1e-8];
  .tst.assert_approx[label," statsmodels fval";r`fval;c`sm_fval;1e-8];
  .tst.assert[label," improves on local basin";r[`fval]<=c`local_min];
  .tst.assert_equal[label," hops";r`iterations;60];
 } each extra`basinhopping;
system "S ",string exBasinSeed;
