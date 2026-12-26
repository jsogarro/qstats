/ test_numdiff_root.q — Unit and validation tests for Wave 3 .opt functions
/ Covers edge cases, projections, non-convergence flags, and invalid_arg checks.

-1 "\n--- Numdiff & 1D Root/Min Unit & Validation Tests ---";

/ ----- 1. approx_fprime / grad unit & validation -----
-1 "\nTesting .opt.{approx_fprime,grad} edge cases & validation:";

/ Scalar x with scalar f and vector f
.tst.assert_approx["approx_fprime scalar x, scalar f (ctr)";.opt.approx_fprime[{x*x*x};2f;enlist[`centered]!enlist 1b];12f;1e-8];
.tst.assert_approx["grad scalar x, scalar f";.opt.grad[{x*x*x};2f];12f;1e-8];
.tst.assert_approx["approx_fprime scalar x, vector f";.opt.approx_fprime[{(x*x;2f*x)};3f;enlist[`centered]!enlist 1b];6 2f;1e-8];

/ Integer and mixed numeric vectors promoted to float
.tst.assert_approx["grad integer vector x";.opt.grad[{sum x*x};1 2 3];2 4 6f;1e-8];
.tst.assert_approx["grad mixed numeric vector x";.opt.grad[{sum x*x};(1;2.5;3h)];2 5 6f;1e-8];

/ Projected callable closing over data
f_proj:{[w;x] sum w*x*x}[1 3 5f;];
.tst.assert_approx["grad projected callable";.opt.grad[f_proj;2 1 -1f];4 6 -10f;1e-8];

/ Validation errors for approx_fprime
.tst.assert_throws["approx_fprime unknown opt key";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`bogus]!enlist 1]}];
.tst.assert_throws["approx_fprime non-dict opts";{.opt.approx_fprime[{sum x*x};1 2f;1 2]}];
.tst.assert_throws["approx_fprime keyed-table opts";{.opt.approx_fprime[{sum x*x};1 2f;([a:`long$()] b:`long$())]}];
.tst.assert_throws["approx_fprime symbol-null epsilon";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist `]}];
.tst.assert_throws["approx_fprime non-callable f";{.opt.approx_fprime[42;1 2f;()!()]}];
.tst.assert_throws["approx_fprime empty x";{.opt.approx_fprime[{sum x*x};`float$();()!()]}];
.tst.assert_throws["approx_fprime 2D matrix x";{.opt.approx_fprime[{sum raze x};(1 2f;3 4f);()!()]}];
.tst.assert_throws["approx_fprime symbol x";{.opt.approx_fprime[{x};`a`b;()!()]}];
.tst.assert_throws["approx_fprime null x";{.opt.approx_fprime[{sum x*x};1 0n;()!()]}];
.tst.assert_throws["approx_fprime inf x";{.opt.approx_fprime[{sum x*x};1f,0w;()!()]}];
.tst.assert_throws["approx_fprime int inf 0W x";{.opt.approx_fprime[{sum x*x};(1;0W);()!()]}];
.tst.assert_throws["approx_fprime int inf 0Wi x";{.opt.approx_fprime[{sum x*x};(1i;0Wi);()!()]}];
.tst.assert_throws["approx_fprime int inf 0Wh x";{.opt.approx_fprime[{sum x*x};(1h;0Wh);()!()]}];
.tst.assert_throws["approx_fprime non-bool centered";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`centered]!enlist 1]}];
.tst.assert_throws["approx_fprime zero epsilon";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist 0f]}];
.tst.assert_throws["approx_fprime negative epsilon";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist -1e-4]}];
.tst.assert_throws["approx_fprime inf epsilon";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist 0w]}];
.tst.assert_throws["approx_fprime wrong-len epsilon vec";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist 1e-4 1e-4 1e-4]}];
.tst.assert_throws["approx_fprime bad entry in epsilon vec";{.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist 1e-4 0f]}];
.tst.assert_throws["approx_fprime empty f output";{.opt.approx_fprime[{`float$()};1 2f;()!()]}];
.tst.assert_throws["approx_fprime non-numeric f output";{.opt.approx_fprime[{"abc"};1 2f;()!()]}];

/ ----- 2. approx_hess1 / approx_hess2 / approx_hess3 / hess unit & validation -----
-1 "\nTesting .opt.{approx_hess1,approx_hess2,approx_hess3,hess} edge cases & validation:";

f_q2:{[x] (2f*(x 0)*x 0)+((3f*(x 0)*x 1)+5f*(x 1)*x 1)};
h1_q2:.opt.approx_hess1[f_q2;1 2f;()!()];
h2_q2:.opt.approx_hess2[f_q2;1 2f;()!()];
h3_q2:.opt.approx_hess3[f_q2;1 2f;()!()];
.tst.assert_equal["approx_hess1 symmetric";h1_q2;flip h1_q2];
.tst.assert_equal["approx_hess2 symmetric";h2_q2;flip h2_q2];
.tst.assert_equal["approx_hess3 symmetric";h3_q2;flip h3_q2];
.tst.assert_approx["hess exact quadratic";raze .opt.hess[f_q2;1 2f];4 3 3 10f;1e-7];

/ Scalar x returns 1x1 matrix
.tst.assert_approx["hess scalar x returns 1x1";raze .opt.hess[{x*x*x};2f];enlist 12f;1e-5];
.tst.assert_equal["hess scalar x shape";(count h;count first h:.opt.hess[{x*x*x};2f]);1 1];

/ approx_hess1/2 return_grad shape
rg1:.opt.approx_hess1[f_q2;1 2f;enlist[`return_grad]!enlist 1b];
.tst.assert_equal["approx_hess1 return_grad keys";asc key rg1;asc `hess`grad];
rg2:.opt.approx_hess2[f_q2;1 2f;enlist[`return_grad]!enlist 1b];
.tst.assert_equal["approx_hess2 return_grad keys";asc key rg2;asc `hess`grad];

/ Validation errors for approx_hess*
.tst.assert_throws["approx_hess3 rejects return_grad";{.opt.approx_hess3[f_q2;1 2f;enlist[`return_grad]!enlist 1b]}];
.tst.assert_throws["approx_hess1 unknown opt key";{.opt.approx_hess1[f_q2;1 2f;enlist[`bogus]!enlist 1]}];
.tst.assert_throws["approx_hess2 unknown opt key";{.opt.approx_hess2[f_q2;1 2f;enlist[`bogus]!enlist 1]}];
.tst.assert_throws["approx_hess1 non-bool return_grad";{.opt.approx_hess1[f_q2;1 2f;enlist[`return_grad]!enlist 1]}];
.tst.assert_throws["approx_hess1 vector-valued f";{.opt.approx_hess1[{x};1 2f;()!()]}];
.tst.assert_throws["approx_hess2 vector-valued f";{.opt.approx_hess2[{x};1 2f;()!()]}];
.tst.assert_throws["approx_hess3 vector-valued f";{.opt.approx_hess3[{x};1 2f;()!()]}];
.tst.assert_throws["approx_hess3 empty x";{.opt.approx_hess3[f_q2;`float$();()!()]}];
.tst.assert_throws["approx_hess3 non-finite x";{.opt.approx_hess3[f_q2;1 0n;()!()]}];
.tst.assert_throws["approx_hess3 bad epsilon";{.opt.approx_hess3[f_q2;1 2f;enlist[`epsilon]!enlist -1f]}];
.tst.assert_throws["approx_hess3 non-callable f";{.opt.approx_hess3[123;1 2f;()!()]}];

/ ----- 3. brent unit & validation -----
-1 "\nTesting .opt.brent edge cases & validation:";

/ Endpoint roots and equal bounds
r_ep1:.opt.brent[{x-2f};2f;5f;()!()];
.tst.assert_equal["brent endpoint lo x";r_ep1`x;2f];
.tst.assert_equal["brent endpoint lo iters";r_ep1`iterations;0];
.tst.assert_equal["brent endpoint lo converged";r_ep1`converged;1b];

r_ep2:.opt.brent[{x-2f};0f;2f;()!()];
.tst.assert_equal["brent endpoint hi x";r_ep2`x;2f];
.tst.assert_equal["brent endpoint hi iters";r_ep2`iterations;0];

r_eq:.opt.brent[{x-2f};2f;2f;()!()];
.tst.assert_equal["brent equal bounds at root";r_eq`x;2f];
.tst.assert_equal["brent equal bounds converged";r_eq`converged;1b];

/ Large-magnitude opposite signs (no fa*fb overflow)
r_huge:.opt.brent[{1e200*x-1.5};0f;3f;()!()];
.tst.assert_equal["brent huge f converged";r_huge`converged;1b];
.tst.assert_approx["brent huge f x";r_huge`x;1.5;1e-10];

/ Projected callable
r_bproj:.opt.brent[{[c;x] (x*x)-c}[7f;];2f;3f;()!()];
.tst.assert_approx["brent projected callable";r_bproj`x;sqrt 7f;1e-11];

/ Non-convergence returns converged:0b without throwing
r_nc0:.opt.brent[{(x*x*x)-x+2f};1f;2f;enlist[`maxiter]!enlist 0];
.tst.assert_equal["brent maxiter=0 converged=0b";r_nc0`converged;0b];
.tst.assert_equal["brent maxiter=0 iterations=0";r_nc0`iterations;0];
.tst.assert["brent maxiter=0 non-empty message";0<count r_nc0`message];

r_nc1:.opt.brent[{(x*x*x)-x+2f};1f;2f;enlist[`maxiter]!enlist 1];
.tst.assert_equal["brent maxiter=1 converged=0b";r_nc1`converged;0b];
.tst.assert_equal["brent maxiter=1 iterations=1";r_nc1`iterations;1];

/ Interior non-finite evaluation returns converged:0b
r_bnan:.opt.brent[{$[x=0f;-1f;x=2f;1f;0n]};0f;2f;()!()];
.tst.assert_equal["brent interior NaN converged=0b";r_bnan`converged;0b];

/ Validation errors for brent
.tst.assert_throws["brent same sign";{.opt.brent[{1f+x*x};-1f;1f;()!()]}];
.tst.assert_throws["brent equal bounds non-root";{.opt.brent[{x-2f};1f;1f;()!()]}];
.tst.assert_throws["brent null lo";{.opt.brent[{x};0n;1f;()!()]}];
.tst.assert_throws["brent inf hi";{.opt.brent[{x};-1f;0w;()!()]}];
.tst.assert_throws["brent int inf 0W hi";{.opt.brent[{x};-1f;0W;()!()]}];
.tst.assert_throws["brent vector lo";{.opt.brent[{x};-1 0f;1f;()!()]}];
.tst.assert_throws["brent non-callable f";{.opt.brent[`foo;-1f;1f;()!()]}];
.tst.assert_throws["brent unknown opt key";{.opt.brent[{x};-1f;1f;enlist[`bogus]!enlist 1]}];
.tst.assert_throws["brent xtol <= 0";{.opt.brent[{x};-1f;1f;enlist[`xtol]!enlist 0f]}];
.tst.assert_throws["brent rtol < 0";{.opt.brent[{x};-1f;1f;enlist[`rtol]!enlist -1e-12]}];
.tst.assert_throws["brent maxiter < 0";{.opt.brent[{x};-1f;1f;enlist[`maxiter]!enlist -1]}];
.tst.assert_throws["brent non-int maxiter";{.opt.brent[{x};-1f;1f;enlist[`maxiter]!enlist 1.5]}];
.tst.assert_throws["brent NaN at endpoint";{.opt.brent[{$[x<0f;0n;x-1f]};-1f;2f;()!()]}];

/ ----- 4. brentq_expanding unit & validation -----
-1 "\nTesting .opt.brentq_expanding edge cases & validation:";

/ Function returning 0n at initial start_low=-1f (domain x > 0)
r_bqe_nan:.opt.brentq_expanding[{(log x)-1f};`low`start_upp!(0.01;2f)];
.tst.assert_approx["brentq_expanding domain-restricted log";r_bqe_nan;exp 1f;1e-5];

/ Function returning 0n at default sl=-1 triggers 3-fraction probe for increasing
r_bqe_probe:.opt.brentq_expanding[{$[x<=0f;0n;(x*x)-4f]};`low`start_upp!(0.1;1f)];
.tst.assert_approx["brentq_expanding with fixed low";r_bqe_probe;2f;1e-5];

/ NaN at sl=-1 with low=0n triggers the 0.25/0.5/0.75 probe and expands right to root
r_bqe_nan_probe:.opt.brentq_expanding[{$[x<=-0.9;0n;x-15f]};`low`start_upp!(0n;1f)];
.tst.assert_approx["brentq_expanding NaN sl probe";r_bqe_nan_probe;15f;1e-5];

/ Projected callable
r_bqe_proj:.opt.brentq_expanding[{[target;x] x-target}[77.5;];()!()];
.tst.assert_approx["brentq_expanding projected callable";r_bqe_proj;77.5;1e-5];

/ Slowly-varying initial bracket (diff 2e-14 < q fuzzy tol 1.1e-13) still detects increasing
r_bqe_exact_lt:.opt.brentq_expanding[{$[x<=1f;-1f+1e-14*x;x-5f]};()!()];
.tst.assert_approx["brentq_expanding exact float lt";r_bqe_exact_lt;5f;1e-5];

/ Validation errors for brentq_expanding
.tst.assert_throws["brentq_expanding start_low > 0";{.opt.brentq_expanding[{x-5f};enlist[`start_low]!enlist 1f]}];
.tst.assert_throws["brentq_expanding start_upp < 0";{.opt.brentq_expanding[{x-5f};enlist[`start_upp]!enlist -1f]}];
.tst.assert_throws["brentq_expanding factor <= 1";{.opt.brentq_expanding[{x-5f};enlist[`factor]!enlist 1f]}];
.tst.assert_throws["brentq_expanding xtol <= 0";{.opt.brentq_expanding[{x-5f};enlist[`xtol]!enlist 0f]}];
.tst.assert_throws["brentq_expanding max_it < 0";{.opt.brentq_expanding[{x-5f};enlist[`max_it]!enlist -1]}];
.tst.assert_throws["brentq_expanding maxiter_bq < 1";{.opt.brentq_expanding[{x-5f};enlist[`maxiter_bq]!enlist 0]}];
.tst.assert_throws["brentq_expanding invalid increasing";{.opt.brentq_expanding[{x-5f};enlist[`increasing]!enlist 2]}];
.tst.assert_throws["brentq_expanding invalid full_output";{.opt.brentq_expanding[{x-5f};enlist[`full_output]!enlist 1]}];
.tst.assert_throws["brentq_expanding unknown opt";{.opt.brentq_expanding[{x-5f};enlist[`bogus]!enlist 1]}];
.tst.assert_throws["brentq_expanding non-callable f";{.opt.brentq_expanding[42;()!()]}];
.tst.assert_throws["brentq_expanding all-NaN f";{.opt.brentq_expanding[{0n};()!()]}];

/ ----- 5. min1 unit & validation -----
-1 "\nTesting .opt.min1 edge cases & validation:";

/ Equal bounds lo = hi
r_m1eq:.opt.min1[{(x-1f)*x-1f};2f;2f;()!()];
.tst.assert_equal["min1 equal bounds converged";r_m1eq`converged;1b];
.tst.assert_approx["min1 equal bounds x";r_m1eq`x;2f;1e-12];
.tst.assert_approx["min1 equal bounds fval";r_m1eq`fval;1f;1e-12];

/ Tight xatol and projected callable
r_m1proj:.opt.min1[{[c;x] d:x-c; d*d}[1.234567;];0f;3f;enlist[`xatol]!enlist 1e-12];
.tst.assert_equal["min1 tight xatol converged";r_m1proj`converged;1b];
.tst.assert_approx["min1 tight xatol x";r_m1proj`x;1.234567;1e-9];

/ Non-convergence when maxiter is tiny
r_m1nc:.opt.min1[{d:x-2.3; d*d};0f;5f;enlist[`maxiter]!enlist 2];
.tst.assert_equal["min1 maxiter=2 converged=0b";r_m1nc`converged;0b];
.tst.assert_equal["min1 maxiter=2 iterations=2";r_m1nc`iterations;2];
.tst.assert["min1 maxiter=2 non-empty message";0<count r_m1nc`message];

/ NaN and infinite objective values return converged:0b
r_m1nan:.opt.min1[{0n};0f;1f;()!()];
.tst.assert_equal["min1 NaN objective converged=0b";r_m1nan`converged;0b];
r_m1inf:.opt.min1[{0w};0f;1f;()!()];
.tst.assert_equal["min1 Inf objective converged=0b";r_m1inf`converged;0b];

/ Flat quartic minimum guards exact IEEE-754 float comparison (defeats q fuzzy <=)
r_m1flat:.opt.min1[{(cos x)+0.5*x*x};-0.5;0.5;()!()];
.tst.assert["min1 flat quartic exact compare";(r_m1flat`converged) and (2e-4>abs r_m1flat`x) and 1e-15>abs (r_m1flat`fval)-1f];

/ Validation errors for min1
.tst.assert_throws["min1 lo > hi";{.opt.min1[{x*x};5f;1f;()!()]}];
.tst.assert_throws["min1 lo > hi within q fuzzy tol";{.opt.min1[{x*x};1f+1e-14;1f;()!()]}];
.tst.assert_throws["min1 null lo";{.opt.min1[{x*x};0n;1f;()!()]}];
.tst.assert_throws["min1 inf hi";{.opt.min1[{x*x};0f;0w;()!()]}];
.tst.assert_throws["min1 int inf 0W hi";{.opt.min1[{x*x};0f;0W;()!()]}];
.tst.assert_throws["min1 vector lo";{.opt.min1[{x*x};0 1f;5f;()!()]}];
.tst.assert_throws["min1 non-callable f";{.opt.min1[99;0f;1f;()!()]}];
.tst.assert_throws["min1 unknown opt key";{.opt.min1[{x*x};0f;1f;enlist[`bogus]!enlist 1]}];
.tst.assert_throws["min1 xatol <= 0";{.opt.min1[{x*x};0f;1f;enlist[`xatol]!enlist 0f]}];
.tst.assert_throws["min1 maxiter < 1";{.opt.min1[{x*x};0f;1f;enlist[`maxiter]!enlist 0]}];
.tst.assert_throws["min1 non-int maxiter";{.opt.min1[{x*x};0f;1f;enlist[`maxiter]!enlist 2.5]}];
