-1 "\n--- Secondary Multivariate Optimisers Unit Tests ---";

/ Reuse the quadratic, double well, barriers and callback probes from test_opt_core.q.
exUnitSeed:system "S";
system "S 202605";
{[m]
  label:string m;
  .tst._cb_log:();
  opts:`method`score`hess`callback!(m;g_sq;h_sq;cb_rec);
  if[m=`basinhopping;opts,:enlist[`niter]!enlist 3];
  r:.opt.fit[f_sq;0 0;opts];
  .tst.assert_equal[label," result types";type each r `x`fval`converged`iterations`message;9 -9 -1 -7 10h];
  .tst.assert_equal[label," default convergence";r`converged;1b];
  .tst.assert_approx[label," default x";r`x;1 2f;1e-5];
  .tst.assert[label," callback count";(0<r`iterations) and r[`iterations]=count .tst._cb_log];
  .tst.assert[label," callback vectors";all {9h=type x} each .tst._cb_log];
  .tst.assert_equal[label," nonfinite start";(.opt.fit[f_init_nan;0 0f;opts])`converged;0b];
 } each `cg`ncg`powell`basinhopping;

{[m]
  opts:`method`score`hess`maxiter!(m;g_rb2;h_rb2;1);
  r:.opt.fit[f_rb2;-1.2 1f;opts];
  .tst.assert_equal[string[m]," budget";(r`converged;r`iterations);(0b;1)];
  opts[`maxiter]:0;
  r:.opt.fit[f_rb2;-1.2 1f;opts];
  .tst.assert_equal[string[m]," zero budget";(r`converged;r`iterations);(0b;0)];
  if[m<>`powell;.tst.assert_equal[string[m]," stationary start";(.opt.fit[f_rb2;1 1f;opts])`converged;1b]];
 } each `cg`ncg`powell;

.tst.assert_approx["cg numerical gradient";(.opt.cg[f_sq;(::);0 0f;()!()])`x;1 2f;1e-6];
{[s;x0;tol]
  f:{[s;x] s*sum x*x}[s;];
  g:{[s;x] (2f*s)*x}[s;];
  r:.opt.cg[f;g;enlist x0;enlist[`gtol]!enlist tol];
  ok:r[`converged] and (tol>=max abs g r`x) and 1e-8>=r`fval;
  .tst.assert["cg scaled quadratic from ",string x0;ok and ((tol=1e-5) or 1e-6>=max abs r`x)];
 }'[1e20 1e-10 1e-17 1e-20 1e20;1 1e6 1e13 1e16 1e-9;1e-16 1e-16 1e-5 1e-5 1e-5];
.tst.assert_approx["ncg numerical derivatives";(.opt.ncg[f_sq;(::);(::);0 0f;()!()])`x;1 2f;1e-6];
.tst.assert_approx["ncg Hessian-vector differences";(.opt.ncg[exF;exG;(::);7 -3 0f;()!()])`x;exCenter;1e-6];
exShiftF:{(exp first x)+((x[1]-2e9)*(x[1]-2e9))-2f*first x};
exShiftG:{((exp first x)-2f),2f*x[1]-2e9};
exShift:.opt.ncg[exShiftF;exShiftG;(::);0 2e9;()!()];
.tst.assert["ncg ignores inactive coordinate scale";exShift[`converged] and 1e-6>=abs (first exShift`x)-log 2f];
exTiny:.opt.ncg[{1e-200*sum x*x};{2e-200*x};{[x] enlist enlist 2e-200};enlist 1f;()!()];
.tst.assert["ncg tiny positive curvature";exTiny[`converged] and 0f=first exTiny`x];
.tst.assert_approx["ncg negative curvature";(.opt.ncg[f_dw;g_dw;h_dw;0.3 0f;()!()])`x;1 0f;1e-6];
.tst.assert_approx["cg rejects null trial";(.opt.cg[f_bar_nan;g_bar_nan;0.8 5f;()!()])`x;0.2 1f;1e-6];
.tst.assert_equal["cg nonfinite gradient";(.opt.cg[f_sq;g_bad;0 0f;()!()])`converged;0b];
.tst.assert_equal["ncg nonfinite Hessian";(.opt.ncg[f_sq;g_sq;{(0n 0f;0 1f)};0 0f;()!()])`converged;0b];
.tst.assert_equal["ncg propagates callback";.tst._throws_msg[{.opt.ncg[f_sq;g_sq;h_sq;0 0f;enlist[`callback]!enlist cb_sep]}];"perfect_separation"];
.tst.assert_approx["powell expands negative bracket";(.opt.powell[{sum (x+150f)*x+150f};enlist 10f;()!()])`x;enlist -150f;1e-5];
.tst.assert_approx["powell finite domain";(.opt.powell[f_bar_inf;0.1 5f;()!()])`x;0.5 1f;1e-5];
exNarrow:{$[any 0.1<abs x;0w;sum (x-0.02)*x-0.02]};
.tst.assert_approx["powell inside two barriers";(.opt.powell[exNarrow;enlist 0f;()!()])`x;enlist 0.02;1e-5];
exFar:.opt.powell[{sum (x-1.00000000000001e16)*x-1.00000000000001e16};enlist 1e16;()!()];
.tst.assert["powell probes distinct floats";exFar[`converged] and 0f=exFar`fval];
.tst.assert_equal["powell unbounded line";(.opt.powell[{neg first x};enlist 0f;()!()])`converged;0b];

exLocal:.opt.basinhopping[f_sq;0 0f;`method`niter!(`nm;0)];
.tst.assert_equal["zero hops local nm";exLocal`x;(.opt.nm[f_sq;0 0f;()!()])`x];
.tst.assert_equal["zero hops iterations";exLocal`iterations;0];
exCold:.opt.basinhopping[f_sq;1 2f;`T`niter!(0f;4)];
.tst.assert_equal["zero temperature keeps best";exCold`fval;0f];
{[temp;accepted]
  system "S 202605";
  .tst._cb_log:();
  opts:`T`niter`callback!(temp;1;cb_rec);
  r:.opt.basinhopping[{1f*any 0.001<abs x};enlist 0f;opts];
  .tst.assert_equal["uphill move at T=",string temp;0f<abs first first .tst._cb_log;accepted];
  .tst.assert_equal["best retained at T=",string temp;r`x;enlist 0f];
 }'[0 1e30;01b];
system "S ",string exUnitSeed;

{[m]
  opts:`method`score`hess`maxiter!(m;g_rb2;h_rb2;2);
  direct:.opt.fit[f_rb2;-1.2 1f;opts];
  sub:opts,`method`min_method!`minimize,m;
  .tst.assert_equal["minimize routes ",string m;.opt.fit[f_rb2;-1.2 1f;sub];direct];
 } each `bfgs`lbfgs`nm`powell`cg`ncg;
.tst.assert_equal["minimize defaults to bfgs";.opt.fit[f_sq;0 0f;enlist[`method]!enlist `minimize];.opt.bfgs[f_sq;(::);0 0f;()!()]];
.tst.assert_throws["minimize excludes newton";{.opt.fit[f_sq;0 0f;`method`min_method!`minimize`newton]}];
.tst.assert_throws["minimize bad submethod type";{.opt.fit[f_sq;0 0f;`method`min_method!(`minimize;"cg")]}];
.tst.assert_throws["minimize wrong option";{.opt.fit[f_sq;0 0f;`method`min_method`gtol!(`minimize;`powell;1e-5)]}];
.tst.assert_throws["min_method requires minimize";{.opt.fit[f_sq;0 0f;`method`min_method!`cg`nm]}];
.tst.assert_throws["cg bad g";{.opt.cg[f_sq;42;0 0f;()!()]}];
.tst.assert_throws["cg gtol";{.opt.cg[f_sq;g_sq;0 0f;enlist[`gtol]!enlist 0f]}];
.tst.assert_throws["ncg bad h";{.opt.ncg[f_sq;g_sq;42;0 0f;()!()]}];
.tst.assert_throws["ncg Hessian shape";{.opt.ncg[f_sq;g_sq;{1 2f};0 0f;()!()]}];
.tst.assert_throws["ncg avextol";{.opt.ncg[f_sq;g_sq;h_sq;0 0f;enlist[`avextol]!enlist -1f]}];
.tst.assert_throws["powell xtol";{.opt.powell[f_sq;0 0f;enlist[`xtol]!enlist 0f]}];
.tst.assert_throws["powell ftol";{.opt.powell[f_sq;0 0f;enlist[`ftol]!enlist 0n]}];
.tst.assert_throws["basinhopping method";{.opt.basinhopping[f_sq;0 0f;enlist[`method]!enlist `cg]}];
.tst.assert_throws["basinhopping niter";{.opt.basinhopping[f_sq;0 0f;enlist[`niter]!enlist 1.5]}];
.tst.assert_throws["basinhopping stepsize";{.opt.basinhopping[f_sq;0 0f;enlist[`stepsize]!enlist -1f]}];
.tst.assert_throws["basinhopping T";{.opt.basinhopping[f_sq;0 0f;enlist[`T]!enlist -1f]}];
.tst.assert_throws["basinhopping unknown key";{.opt.basinhopping[f_sq;0 0f;enlist[`seed]!enlist 1]}];
