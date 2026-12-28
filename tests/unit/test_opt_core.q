/ test_opt_core.q — Unit and validation tests for Wave 4 multivariate optimisers
/ Covers contract shapes, edge cases, indefinite Hessians, non-finite trial rejection,
/ callbacks, non-convergence flags, bounds variants, and invalid_arg checks.

-1 "\n--- Core Multivariate Optimisers Unit & Validation Tests ---";

f_sq:{[x] sum (x-1 2f)*x-1 2f};
g_sq:{[x] 2f*x-1 2f};
h_sq:{[x] (2 0f;0 2f)};
f_rb2:{[x] a:1f-x 0; b:x[1]-(x 0)*x 0; (a*a)+100f*b*b};
g_rb2:{[x] x0:x 0; x1:x 1; b:x1-x0*x0; ((-2f*1f-x0)-400f*x0*b; 200f*b)};
h_rb2:{[x] x0:x 0; x1:x 1; ((2f-400f*x1-3f*x0*x0; -400f*x0); (-400f*x0; 200f))};

/ ----- 1. Return dictionary shapes, types, and defaults -----
-1 "\nTesting return shapes, types, and defaults:";

r_nw:.opt.newton[f_sq;g_sq;h_sq;0 0f;()!()];
.tst.assert["newton required keys";all `x`fval`converged`iterations`message`gopt in key r_nw];
.tst.assert_equal["newton result types";(type r_nw`x;type r_nw`fval;type r_nw`converged;type r_nw`iterations;type r_nw`message;type r_nw`gopt);(9h;-9h;-1h;-7h;10h;9h)];
.tst.assert_equal["newton converged";r_nw`converged;1b];
.tst.assert_approx["newton x";r_nw`x;1 2f;1e-10];
.tst.assert_approx["newton fval";r_nw`fval;0f;1e-12];
.tst.assert_approx["newton gopt";r_nw`gopt;0 0f;1e-10];
.tst.assert_equal["newton default quadratic iterations";r_nw`iterations;2];

r_bf:.opt.bfgs[f_sq;g_sq;0 0f;()!()];
.tst.assert["bfgs required keys";all `x`fval`converged`iterations`message`gopt`Hinv in key r_bf];
.tst.assert_equal["bfgs result types";(type r_bf`x;type r_bf`fval;type r_bf`converged;type r_bf`iterations;type r_bf`message;type r_bf`gopt;type r_bf`Hinv);(9h;-9h;-1h;-7h;10h;9h;0h)];
.tst.assert_equal["bfgs Hinv shape";(count r_bf`Hinv;count first r_bf`Hinv;type first r_bf`Hinv);(2;2;9h)];
.tst.assert_approx["bfgs x";r_bf`x;1 2f;1e-8];

r_lb:.opt.lbfgs[f_sq;g_sq;0 0f;()!()];
.tst.assert["lbfgs required keys";all `x`fval`converged`iterations`message`gopt in key r_lb];
.tst.assert_equal["lbfgs result types";(type r_lb`x;type r_lb`fval;type r_lb`converged;type r_lb`iterations;type r_lb`message;type r_lb`gopt);(9h;-9h;-1h;-7h;10h;9h)];
.tst.assert_approx["lbfgs x";r_lb`x;1 2f;1e-8];

r_nm:.opt.nm[f_sq;0 0f;()!()];
.tst.assert["nm required keys";all `x`fval`converged`iterations`message in key r_nm];
.tst.assert_equal["nm result types";(type r_nm`x;type r_nm`fval;type r_nm`converged;type r_nm`iterations;type r_nm`message);(9h;-9h;-1h;-7h;10h)];
.tst.assert_approx["nm x";r_nm`x;1 2f;1e-4];

/ Empty typed symbol opts (`$())!() accepted everywhere
.tst.assert_equal["newton empty sym opts";(.opt.newton[f_sq;g_sq;h_sq;0 0f;(`$())!()])`converged;1b];
.tst.assert_equal["bfgs empty sym opts";(.opt.bfgs[f_sq;g_sq;0 0f;(`$())!()])`converged;1b];
.tst.assert_equal["lbfgs empty sym opts";(.opt.lbfgs[f_sq;g_sq;0 0f;(`$())!()])`converged;1b];
.tst.assert_equal["nm empty sym opts";(.opt.nm[f_sq;0 0f;(`$())!()])`converged;1b];
.tst.assert_equal["fit empty sym opts";(.opt.fit[f_sq;0 0f;(`$())!()])`converged;1b];

/ Integer and mixed numeric x0 promoted to float; 1D vector x0 works
.tst.assert_approx["newton int x0";(.opt.newton[f_sq;g_sq;h_sq;0 0;()!()])`x;1 2f;1e-10];
.tst.assert_approx["bfgs mixed x0";(.opt.bfgs[f_sq;g_sq;(0;0f);()!()])`x;1 2f;1e-8];
.tst.assert_approx["lbfgs int x0";(.opt.lbfgs[f_sq;g_sq;0 0;()!()])`x;1 2f;1e-8];
.tst.assert_approx["nm int x0";(.opt.nm[f_sq;0 0;()!()])`x;1 2f;1e-4];

f_1d:{[x] d:(x 0)-3.5; d*d};
g_1d:{[x] enlist 2f*(x 0)-3.5};
h_1d:{[x] enlist enlist 2f};
.tst.assert_approx["newton 1d";(.opt.newton[f_1d;g_1d;h_1d;enlist 0f;()!()])`x;enlist 3.5;1e-10];
r_bf1:.opt.bfgs[f_1d;g_1d;enlist 0f;()!()];
.tst.assert_approx["bfgs 1d x";r_bf1`x;enlist 3.5;1e-8];
.tst.assert_equal["bfgs 1d Hinv shape";(count r_bf1`Hinv;count first r_bf1`Hinv);(1;1)];
hist_scaled:.opt._lbfgs_push[(();();());enlist 1e-160;enlist 1e160;1];
.tst.assert_approx["lbfgs curvature survives rescaling";hist_scaled 2;enlist 1f;1e-12];
.tst.assert_approx["lbfgs 1d";(.opt.lbfgs[f_1d;g_1d;enlist 0f;()!()])`x;enlist 3.5;1e-8];
.tst.assert_approx["nm 1d";(.opt.nm[f_1d;enlist 0f;()!()])`x;enlist 3.5;1e-4];

/ ----- 2. Numerical fallbacks & custom epsilon -----
-1 "\nTesting numerical derivative fallbacks and custom epsilon:";

.tst.assert_approx["newton g=(::) only";(.opt.newton[f_sq;(::);h_sq;0 0f;()!()])`x;1 2f;1e-8];
.tst.assert_approx["newton h=(::) only";(.opt.newton[f_sq;g_sq;(::);0 0f;()!()])`x;1 2f;1e-8];
.tst.assert_approx["newton both (::)";(.opt.newton[f_sq;(::);(::);0 0f;()!()])`x;1 2f;1e-8];
.tst.assert_approx["bfgs g=(::) scalar eps";(.opt.bfgs[f_sq;(::);0 0f;enlist[`epsilon]!enlist 1e-5])`x;1 2f;1e-7];
.tst.assert_approx["bfgs g=(::) vec eps";(.opt.bfgs[f_sq;(::);0 0f;enlist[`epsilon]!enlist 1e-5 2e-5])`x;1 2f;1e-7];
.tst.assert_approx["bfgs g analytic with eps opt";(.opt.bfgs[f_sq;g_sq;0 0f;enlist[`epsilon]!enlist 1e-5])`x;1 2f;1e-8];

/ ----- 3. Indefinite & singular Hessian in .opt.newton -----
-1 "\nTesting .opt.newton indefinite and singular Hessian handling:";

/ Double-well f(x) = (x0^2 - 1)^2 + x1^2; at x0 = 0.3 1f, H[0;0] = 12*0.09 - 4 = -2.92 < 0 (indefinite)
f_dw:{[x] u:((x 0)*x 0)-1f; (u*u)+(x 1)*x 1};
g_dw:{[x] u:((x 0)*x 0)-1f; (4f*(x 0)*u; 2f*x 1)};
h_dw:{[x] (((12f*(x 0)*x 0)-4f; 0f); (0f; 2f))};
r_dw:.opt.newton[f_dw;g_dw;h_dw;0.3 1f;`tol`maxiter!(1e-9;100)];
.tst.assert_equal["newton indefinite H converged";r_dw`converged;1b];
.tst.assert_approx["newton indefinite H fval";r_dw`fval;0f;1e-10];
.tst.assert_approx["newton indefinite H |x0|";abs first r_dw`x;1f;1e-6];
.tst.assert_approx["newton indefinite H x1";last r_dw`x;0f;1e-6];

/ Singular (rank-1) Hessian with ridge_factor:0f falls back to .la.lstsq cleanly
f_sing:{[x] s:(x 0)+(x 1)-2f; s*s};
g_sing:{[x] s:2f*(x 0)+(x 1)-2f; (s;s)};
h_sing:{[x] (2 2f;2 2f)};
r_sing:.opt.newton[f_sing;g_sing;h_sing;0 0f;`ridge_factor`tol!(0f;1e-10)];
.tst.assert_equal["newton singular H ridge=0 converged";r_sing`converged;1b];
.tst.assert_approx["newton singular H sum x = 2";sum r_sing`x;2f;1e-8];
.tst.assert_approx["newton singular H fval";r_sing`fval;0f;1e-12];

/ ----- 4. Non-finite (0w / 0n) trial step rejection & non-finite x0 -----
-1 "\nTesting non-finite trial step rejection and non-finite initial value:";

/ Objective returning 0w for x[0] <= 0 (mimics log/NB barrier) with minimum at (0.5; 1)
f_bar_inf:{[x] if[(x 0)<=0f;:0w]; (((x 0)-0.5)*((x 0)-0.5))+((x 1)-1f)*((x 1)-1f)};
g_bar_inf:{[x] if[(x 0)<=0f;:0w 0w]; (2f*(x 0)-0.5; 2f*(x 1)-1f)};
h_bar_inf:{[x] (2 0f;0 2f)};
/ Objective returning 0n for x[0] <= 0 with steeper initial gradient that overshoots into x[0] <= 0
f_bar_nan:{[x] if[(x 0)<=0f;:0n]; ((10f*((x 0)-0.2)*((x 0)-0.2)))+((x 1)-1f)*((x 1)-1f)};
g_bar_nan:{[x] if[(x 0)<=0f;:0n 0n]; (20f*(x 0)-0.2; 2f*(x 1)-1f)};

r_bar_nw:.opt.newton[f_bar_inf;g_bar_inf;h_bar_inf;0.1 5f;()!()];
.tst.assert_equal["newton interior convergence";r_bar_nw`converged;1b];
.tst.assert_approx["newton interior optimum";r_bar_nw`x;0.5 1f;1e-8];
r_bar_bf:.opt.bfgs[f_bar_inf;g_bar_inf;0.1 5f;()!()];
.tst.assert_equal["bfgs interior convergence";r_bar_bf`converged;1b];
.tst.assert_approx["bfgs interior optimum";r_bar_bf`x;0.5 1f;1e-6];
.tst.assert_equal["bfgs rejects 0n trial";(.opt.bfgs[f_bar_nan;g_bar_nan;0.8 5f;()!()])`converged;1b];
.tst.assert_approx["bfgs 0n trial x";(.opt.bfgs[f_bar_nan;g_bar_nan;0.8 5f;()!()])`x;0.2 1f;1e-6];
.tst.assert_equal["lbfgs rejects 0n trial";(.opt.lbfgs[f_bar_nan;g_bar_nan;0.8 5f;()!()])`converged;1b];
.tst.assert_approx["lbfgs 0n trial x";(.opt.lbfgs[f_bar_nan;g_bar_nan;0.8 5f;()!()])`x;0.2 1f;1e-6];
.tst.assert_equal["nm rejects 0n trial";(.opt.nm[f_bar_nan;0.8 5f;()!()])`converged;1b];
.tst.assert_approx["nm 0n trial x";(.opt.nm[f_bar_nan;0.8 5f;()!()])`x;0.2 1f;1e-3];

/ Non-finite initial f(x0) returns converged:0b without crashing
f_init_nan:{[x] 0n};
f_init_inf:{[x] 0w};
.tst.assert_equal["newton non-finite x0 converged=0b";(.opt.newton[f_init_nan;g_sq;h_sq;0 0f;()!()])`converged;0b];
f_isolated:{$[0f=first x;0f;0w]};
r_isolated:.opt.newton[f_isolated;{enlist 1f};{enlist enlist 1e10};enlist 0f;()!()];
.tst.assert_equal["newton rejected sub-tolerance step";r_isolated`converged;0b];
g_bad:{(count x)#0n};
.tst.assert_equal["newton non-finite gradient";(.opt.newton[f_sq;g_bad;h_sq;0 0f;()!()])`converged;0b];
.tst.assert_equal["newton non-finite Hessian";(.opt.newton[f_sq;g_sq;{(0n 0f;0 1f)};0 0f;()!()])`converged;0b];
.tst.assert_equal["bfgs non-finite gradient";(.opt.bfgs[f_sq;g_bad;0 0f;()!()])`converged;0b];
.tst.assert_equal["lbfgs non-finite gradient";(.opt.lbfgs[f_sq;g_bad;0 0f;()!()])`converged;0b];
.tst.assert_equal["bfgs non-finite x0 converged=0b";(.opt.bfgs[f_init_inf;g_sq;0 0f;()!()])`converged;0b];
.tst.assert_equal["lbfgs non-finite x0 converged=0b";(.opt.lbfgs[f_init_nan;g_sq;0 0f;()!()])`converged;0b];
.tst.assert_equal["nm non-finite x0 converged=0b";(.opt.nm[f_init_inf;0 0f;()!()])`converged;0b];

/ ----- 5. Non-convergence flags & already-optimal x0 -----
-1 "\nTesting maxiter non-convergence and already-optimal x0:";

r_nc_nw:.opt.newton[f_rb2;g_rb2;h_rb2;-1.2 1f;enlist[`maxiter]!enlist 1];
.tst.assert_equal["newton maxiter=1 converged=0b";r_nc_nw`converged;0b];
.tst.assert_equal["newton maxiter=1 iterations=1";r_nc_nw`iterations;1];

/ Scaling the argument makes the first Newton step 5e-10 while the gradient is still -0.625.
f_scaled_nw:{u:1e9*first x; 1e-9*u*u*0.5+0.25*u*u};
g_scaled_nw:{u:1e9*x; u+u*u*u};
h_scaled_nw:{u:1e9*first x; enlist enlist 1e9*1f+3f*u*u};
scaled_nw:.opt.newton[f_scaled_nw;g_scaled_nw;h_scaled_nw;enlist -1e-9;];
r_step:scaled_nw[()!()];
.tst.assert["newton default stops at first tiny step";(r_step`converged) and 1=r_step`iterations];
.tst.assert_approx["newton default residual gradient";r_step`gopt;enlist -0.625;1e-12];

{[v]
  msg:@[{scaled_nw[enlist[`gtol]!enlist x];""};v;{x}];
  .tst.assert["newton rejects gtol ",-3!v;msg like "invalid_arg: gtol *"]
 } each (0f;-1f;0n;0w;-0w;0W);

{[v]
  r:scaled_nw[enlist[`gtol]!enlist v];
  .tst.assert["newton accepts numeric gtol ",-3!v;(r`converged) and 0=r`iterations]
 } each (2;2i);

r_gt:scaled_nw[enlist[`gtol]!enlist 1e-10];
.tst.assert["newton continues past tiny step";(r_gt`converged) and 1<r_gt`iterations];
.tst.assert["newton satisfies gtol";1e-10>=max abs r_gt`gopt];
r_limit:scaled_nw[`gtol`maxiter!(1e-10;2)];
.tst.assert["newton gtol above target at limit";(not r_limit`converged) and (2=r_limit`iterations) and 1e-10<max abs r_limit`gopt];
.tst.assert_equal["newton gtol budget message";r_limit`message;"maximum iterations reached"];
r_bound:.opt.fit[f_sq;0 0f;`method`score`hess`gtol!(`newton;g_sq;h_sq;4f)];
.tst.assert["fit newton accepts initial max abs gradient equal to gtol";(r_bound`converged) and 0=r_bound`iterations];
r_large:.opt.newton[f_sq;g_sq;h_sq;0 0f;enlist[`gtol]!enlist 1e-8];
.tst.assert["newton meets gtol after a large step";(r_large`converged) and 1=r_large`iterations];
r_last:.opt.newton[f_sq;g_sq;h_sq;0 0f;`gtol`maxiter!(1e-8;1)];
.tst.assert["newton maxiter takes precedence when the last step meets gtol";(not r_last`converged) and (1=r_last`iterations) and 1e-8>=max abs r_last`gopt];

/ The full step reaches zero gradient but raises f by 3 eps, above 2.625 eps.
f_upper:{u:first x; 1.3125+.opt._EPS*u*-4f+u*2f+u*20f-15f*u};
g_upper:{.opt._EPS*-4f+x*4f+x*60f-60f*x};
h_upper:{enlist .opt._EPS*4f+x*120f-180f*x};
r_upper:.opt.newton[f_upper;g_upper;h_upper;enlist 0f;`gtol`ridge_factor`maxiter!(1e-17;0f;1)];
.tst.assert_equal["newton backtracks above the rounding allowance";r_upper`x;enlist 0.5];

/ Cancellation raises f by two eps. Below 1 the same increase exceeds the allowance.
f_cancel_nw:{[base;x] u:first x; (base+((4f+u)-4f)-u)+0.5*u*u};
{[start;ridge]
  r:.opt.newton[f_cancel_nw[1f;];{x};{enlist enlist 1f};enlist start;`gtol`ridge_factor`maxiter!(1e-10;ridge;1)];
  .tst.assert["newton rejects two eps below one at ",-3!start;(first r`x)>start*ridge%1f+ridge]
 }'[7.8e-9 6e-9;1 0f];
f_round_nw:f_cancel_nw[1f+2f*.opt._EPS;];
.tst.assert["newton rounding fixture reaches the exact allowance";(0f=1f-f_round_nw enlist 6e-9) and (2f*.opt._EPS)=f_round_nw[enlist 0f]-1f];
round_nw:.opt.newton[f_round_nw;{x};{enlist enlist 1f};;`tol`gtol`ridge_factor!(1e-10;1e-10;1f)];
r_round:round_nw[enlist 7.8e-9];
.tst.assert["newton accepts rounded improvement and keeps iterating";(r_round`converged) and (7=r_round`iterations) and 1e-10>=max abs r_round`gopt];
r_full:.opt.newton[f_round_nw;{x};{enlist enlist 1f};enlist 6e-9;`tol`gtol`ridge_factor!(1e-10;1e-10;0f)];
.tst.assert["newton accepts rounded step reaching gtol";(r_full`converged) and (1=r_full`iterations) and 1e-10>=max abs r_full`gopt];
r_stall:.opt.newton[{$[0f=first x;1f;1f+.opt._EPS]};{enlist 1e-9};{enlist enlist 1f};enlist 0f;enlist[`gtol]!enlist 1e-10];
.tst.assert_equal["newton rejects rounded increase without gradient improvement";r_stall`message;"line search failed to find descent step"];

r_nc_bf:.opt.bfgs[f_rb2;g_rb2;-1.2 1f;enlist[`maxiter]!enlist 1];
.tst.assert_equal["bfgs maxiter=1 converged=0b";r_nc_bf`converged;0b];
.tst.assert_equal["bfgs maxiter=1 iterations=1";r_nc_bf`iterations;1];
r_first_bf:.opt.bfgs[f_sq;g_sq;0 0f;enlist[`maxiter]!enlist 1];
.tst.assert_approx["bfgs SciPy first Wolfe trial";r_first_bf`x;1 2f*1.01%sqrt 5f;1e-12];
.tst.assert_approx["bfgs preserves orthogonal initial curvature";r_first_bf[`Hinv] mmu 2 -1f;2 -1f;1e-12];

r_nc_lb:.opt.lbfgs[f_rb2;g_rb2;-1.2 1f;enlist[`maxiter]!enlist 1];
.tst.assert_equal["lbfgs maxiter=1 converged=0b";r_nc_lb`converged;0b];
.tst.assert_equal["lbfgs maxiter=1 iterations=1";r_nc_lb`iterations;1];

r_nc_nm:.opt.nm[f_rb2;-1.2 1f;enlist[`maxiter]!enlist 2];
.tst.assert_equal["nm maxiter=2 converged=0b";r_nc_nm`converged;0b];
.tst.assert_equal["nm maxiter=2 iterations=2";r_nc_nm`iterations;2];

/ scipy.optimize.fmin counts the initial simplex before the first reflection.
.tst.assert_approx["nm maxiter=1 initial best";(.opt.nm[f_sq;0 0f;enlist[`maxiter]!enlist 1])`x;0 0.00025;1e-14];
.tst.assert_approx["nm maxiter=2 first expansion";(.opt.nm[f_sq;0 0f;enlist[`maxiter]!enlist 2])`x;0.000375 0.000375;1e-14];
.tst.assert_equal["nm converged iteration count";r_nm`iterations;66];

/ A positive iteration limit takes precedence over convergence at that limit.
two_steps:enlist[`maxiter]!enlist 2;
.tst.assert_equal["newton reaches budget at tolerance";(.opt.newton[f_sq;g_sq;h_sq;0 0f;two_steps])`converged;0b];
.tst.assert_equal["bfgs reaches budget at tolerance";(.opt.bfgs[f_sq;g_sq;0 0f;two_steps])`converged;0b];
.tst.assert_equal["lbfgs reaches budget at tolerance";(.opt.lbfgs[f_sq;g_sq;0 0f;two_steps])`converged;0b];

/ Starting at exact optimum converges in 0 iterations even with maxiter=0
.tst.assert_equal["newton at opt maxiter=0";(.opt.newton[f_sq;g_sq;h_sq;1 2f;enlist[`maxiter]!enlist 0])`converged;1b];
.tst.assert_equal["bfgs at opt maxiter=0";(.opt.bfgs[f_sq;g_sq;1 2f;enlist[`maxiter]!enlist 0])`converged;1b];
.tst.assert_equal["lbfgs at opt maxiter=0";(.opt.lbfgs[f_sq;g_sq;1 2f;enlist[`maxiter]!enlist 0])`converged;1b];
.tst.assert_equal["newton non-opt maxiter=0";(.opt.newton[f_sq;g_sq;h_sq;0 0f;enlist[`maxiter]!enlist 0])`converged;0b];
.tst.assert_equal["bfgs non-opt maxiter=0";(.opt.bfgs[f_sq;g_sq;0 0f;enlist[`maxiter]!enlist 0])`converged;0b];
.tst.assert_equal["lbfgs non-opt maxiter=0";(.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`maxiter]!enlist 0])`converged;0b];
.tst.assert_equal["nm non-opt maxiter=0";(.opt.nm[f_sq;0 0f;enlist[`maxiter]!enlist 0])`converged;0b];

/ ----- 6. Callback option -----
-1 "\nTesting callback option across all Wave 4 optimisers:";

.tst._cb_log:();
cb_rec:{[xk] .tst._cb_log,:enlist xk};

/ A one-ULP increase reduces the gradient norm from four to one, but Armijo can undo it.
f_cycle:{u:first x; 4503599627370496f+u*-4f+u*2f+u*24.5+u*-35f+13.5*u};
g_cycle:{-4f+x*4f+x*73.5+x*-140f+67.5*x};
h_cycle:{enlist 4f+x*147f+x*-420f+270f*x};
.tst._cb_log:();
r_cycle:.opt.newton[f_cycle;g_cycle;h_cycle;enlist 0f;`gtol`ridge_factor`maxiter`callback!(0.1;0f;6;cb_rec)];
.tst.assert_equal["newton backtracks instead of reversing a rounded increase";2#raze .tst._cb_log;1 0.5f];

.tst._cb_log:();
rc_nw:.opt.newton[f_rb2;g_rb2;h_rb2;-1.2 1f;enlist[`callback]!enlist cb_rec];
.tst.assert["newton callback called";(0<count .tst._cb_log) and (count .tst._cb_log)=rc_nw`iterations];
.tst.assert["newton callback float vecs";all {9h=type x} each .tst._cb_log];

.tst._cb_log:();
rc_bf:.opt.bfgs[f_rb2;g_rb2;-1.2 1f;enlist[`callback]!enlist cb_rec];
.tst.assert["bfgs callback called";(0<count .tst._cb_log) and (count .tst._cb_log)=rc_bf`iterations];
.tst.assert["bfgs callback float vecs";all {9h=type x} each .tst._cb_log];

.tst._cb_log:();
rc_lb:.opt.lbfgs[f_rb2;g_rb2;-1.2 1f;enlist[`callback]!enlist cb_rec];
.tst.assert["lbfgs callback called";(0<count .tst._cb_log) and (count .tst._cb_log)=rc_lb`iterations];
.tst.assert["lbfgs callback float vecs";all {9h=type x} each .tst._cb_log];

.tst._cb_log:();
rc_nm:.opt.nm[f_sq;0 0f;enlist[`callback]!enlist cb_rec];
.tst.assert["nm callback called";(0<count .tst._cb_log) and (count .tst._cb_log)=rc_nm`iterations];

.tst._cb_log:();
rc_fit:.opt.fit[f_rb2;-1.2 1f;`method`score`callback!(`bfgs;g_rb2;cb_rec)];
.tst.assert["fit callback called";(0<count .tst._cb_log) and (count .tst._cb_log)=rc_fit`iterations];

/ Callback signal propagates cleanly (for Area 04 separation check)
cb_sep:{[xk] '"perfect_separation"};
.tst.assert_equal["newton callback signal propagates";.tst._throws_msg[{.opt.newton[f_rb2;g_rb2;h_rb2;-1.2 1f;enlist[`callback]!enlist cb_sep]}];"perfect_separation"];
.tst.assert_equal["bfgs callback signal propagates";.tst._throws_msg[{.opt.bfgs[f_rb2;g_rb2;-1.2 1f;enlist[`callback]!enlist cb_sep]}];"perfect_separation"];
.tst.assert_equal["lbfgs callback signal propagates";.tst._throws_msg[{.opt.lbfgs[f_rb2;g_rb2;-1.2 1f;enlist[`callback]!enlist cb_sep]}];"perfect_separation"];
.tst.assert_equal["nm callback signal propagates";.tst._throws_msg[{.opt.nm[f_sq;0 0f;enlist[`callback]!enlist cb_sep]}];"perfect_separation"];

/ ----- 7. L-BFGS bounds & memory edge cases -----
-1 "\nTesting .opt.lbfgs bounds and memory edge cases:";

/ Infeasible x0 clipped to bounds
r_clip:.opt.lbfgs[f_sq;g_sq;-5 10f;`bounds`pgtol`factr!(((0f;0.5);(0f;1.5));1e-10;0f)];
.tst.assert_equal["lbfgs infeasible x0 converged";r_clip`converged;1b];
.tst.assert_approx["lbfgs infeasible x0 x";r_clip`x;0.5 1.5;1e-8];

/ All-pinned bounds lo=hi converges immediately at pinned point
r_pin:.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist ((3f;3f);(-1f;-1f))];
.tst.assert_equal["lbfgs all-pinned converged";r_pin`converged;1b];
.tst.assert_equal["lbfgs all-pinned iterations=0";r_pin`iterations;0];
.tst.assert_approx["lbfgs all-pinned x";r_pin`x;3 -1f;1e-12];

/ The objective is defined only on the box, including a fixed coordinate.
f_box_only:{if[not (x[0] within 0 2f) and x[1]=0f;'`outside]; f_sq x};
r_box_fd:.opt.lbfgs[f_box_only;(::);0 0f;enlist[`bounds]!enlist (0 2f;0 0f)];
.tst.assert_approx["lbfgs finite differences respect bounds";r_box_fd`x;1 0f;1e-6];

f_steep:{1e12*sum (x-1e6)*x-1e6};
g_steep:{2e12*x-1e6};
r_steep:.opt.lbfgs[f_steep;g_steep;enlist 1e6+1e-8;enlist[`bounds]!enlist 0 2e6];
.tst.assert_equal["lbfgs resolves small steps at a large offset";r_steep`fval;0f];

/ A noisy objective can increase by more than factr permits at the precision floor.
f_noise:{$[first[x]=0f;1f;1f+1e-13]};
r_noise:.opt.lbfgs[f_noise;{1f+0.5*x};enlist 0f;`factr`maxiter!(1f;2)];
.tst.assert_equal["lbfgs uphill trial does not satisfy factr";r_noise`converged;0b];

/ Bounds with (::) and 0n for unbounded sides, and m=1
r_unb:.opt.lbfgs[f_sq;g_sq;0 0f;`bounds`m`pgtol`factr!((((::);0.5);(0n;(::)));1;1e-8;0f)];
.tst.assert_equal["lbfgs (::)/0n bounds m=1 converged";r_unb`converged;1b];
.tst.assert_approx["lbfgs (::)/0n bounds m=1 x";r_unb`x;0.5 2f;1e-6];

/ Single broadcast bound pair with (::)
r_bc2:.opt.lbfgs[f_sq;g_sq;5 5f;`bounds`pgtol`factr!(((::);0.5);1e-8;0f)];
.tst.assert_equal["lbfgs broadcast ((::);0.5) converged";r_bc2`converged;1b];
.tst.assert_approx["lbfgs broadcast ((::);0.5) x";r_bc2`x;0.5 0.5;1e-6];

/ ----- 8. Validation (invalid_arg) checks -----
-1 "\nTesting invalid_arg validation across Wave 4 optimisers:";

/ Bad f, g, h, callback
.tst.assert_throws["newton non-callable f";{.opt.newton[42;g_sq;h_sq;0 0f;()!()]}];
.tst.assert_throws["newton identity f (::)";{.opt.newton[(::);g_sq;h_sq;0 0f;()!()]}];
.tst.assert_throws["newton bad g";{.opt.newton[f_sq;42;h_sq;0 0f;()!()]}];
.tst.assert_throws["newton bad h";{.opt.newton[f_sq;g_sq;42;0 0f;()!()]}];
.tst.assert_throws["bfgs non-callable f";{.opt.bfgs[42;g_sq;0 0f;()!()]}];
.tst.assert_throws["bfgs bad g";{.opt.bfgs[f_sq;`bad;0 0f;()!()]}];
.tst.assert_throws["lbfgs non-callable f";{.opt.lbfgs[42;g_sq;0 0f;()!()]}];
.tst.assert_throws["lbfgs bad g";{.opt.lbfgs[f_sq;1 2;0 0f;()!()]}];
.tst.assert_throws["nm non-callable f";{.opt.nm[42;0 0f;()!()]}];
.tst.assert_throws["fit non-callable f";{.opt.fit[42;0 0f;()!()]}];
.tst.assert_throws["newton bad callback";{.opt.newton[f_sq;g_sq;h_sq;0 0f;enlist[`callback]!enlist 42]}];
.tst.assert_throws["bfgs bad callback";{.opt.bfgs[f_sq;g_sq;0 0f;enlist[`callback]!enlist "cb"]}];
.tst.assert_throws["lbfgs bad callback";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`callback]!enlist 1b]}];
.tst.assert_throws["nm bad callback";{.opt.nm[f_sq;0 0f;enlist[`callback]!enlist `cb]}];

/ Bad x0
.tst.assert_throws["newton empty x0";{.opt.newton[f_sq;g_sq;h_sq;`float$();()!()]}];
.tst.assert_throws["newton scalar x0";{.opt.newton[f_sq;g_sq;h_sq;1f;()!()]}];
.tst.assert_throws["bfgs matrix x0";{.opt.bfgs[f_sq;g_sq;(1 2f;3 4f);()!()]}];
.tst.assert_throws["bfgs null x0";{.opt.bfgs[f_sq;g_sq;0 0n;()!()]}];
.tst.assert_throws["lbfgs inf x0";{.opt.lbfgs[f_sq;g_sq;0f,0w;()!()]}];
.tst.assert_throws["nm int inf x0";{.opt.nm[f_sq;(0;0W);()!()]}];
.tst.assert_throws["fit sym x0";{.opt.fit[f_sq;`a`b;()!()]}];

/ Bad opts container & unknown keys
.tst.assert_throws["newton non-dict opts";{.opt.newton[f_sq;g_sq;h_sq;0 0f;1 2]}];
.tst.assert_throws["bfgs unknown opt";{.opt.bfgs[f_sq;g_sq;0 0f;enlist[`bogus]!enlist 1]}];
.tst.assert_throws["lbfgs unknown opt";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`gtol]!enlist 1e-5]}];
.tst.assert_throws["nm unknown opt";{.opt.nm[f_sq;0 0f;enlist[`gtol]!enlist 1e-5]}];
.tst.assert_throws["newton dup keys";{.opt.newton[f_sq;g_sq;h_sq;0 0f;`tol`tol!(1e-8;1e-6)]}];

/ Out-of-range option values
.tst.assert_throws["newton maxiter < 0";{.opt.newton[f_sq;g_sq;h_sq;0 0f;enlist[`maxiter]!enlist -1]}];
.tst.assert_throws["newton maxiter non-int";{.opt.newton[f_sq;g_sq;h_sq;0 0f;enlist[`maxiter]!enlist 1.5]}];
.tst.assert_throws["newton tol <= 0";{.opt.newton[f_sq;g_sq;h_sq;0 0f;enlist[`tol]!enlist 0f]}];
.tst.assert_throws["newton ridge < 0";{.opt.newton[f_sq;g_sq;h_sq;0 0f;enlist[`ridge_factor]!enlist -1e-10]}];
.tst.assert_throws["bfgs gtol <= 0";{.opt.bfgs[f_sq;g_sq;0 0f;enlist[`gtol]!enlist 0f]}];
.tst.assert_throws["bfgs epsilon <= 0";{.opt.bfgs[f_sq;g_sq;0 0f;enlist[`epsilon]!enlist -1e-5]}];
.tst.assert_throws["bfgs epsilon wrong len";{.opt.bfgs[f_sq;g_sq;0 0f;enlist[`epsilon]!enlist 1e-5 1e-5 1e-5]}];
.tst.assert_throws["lbfgs m < 1";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`m]!enlist 0]}];
.tst.assert_throws["lbfgs pgtol <= 0";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`pgtol]!enlist 0f]}];
.tst.assert_throws["lbfgs factr < 0";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`factr]!enlist -1f]}];
.tst.assert_throws["nm xtol <= 0";{.opt.nm[f_sq;0 0f;enlist[`xtol]!enlist 0f]}];
.tst.assert_throws["nm ftol <= 0";{.opt.nm[f_sq;0 0f;enlist[`ftol]!enlist -1e-4]}];

/ Bad bounds in .opt.lbfgs
.tst.assert_throws["lbfgs bounds wrong len";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist enlist (0f;1f)]}];
.tst.assert_throws["lbfgs bounds lo > hi";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist ((2f;1f);(0f;1f))]}];
.tst.assert_throws["lbfgs bounds lo = +0w";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist ((0w;0w);(0f;1f))]}];
.tst.assert_throws["lbfgs bounds hi = -0w";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist ((-0w;-0w);(0f;1f))]}];
.tst.assert_throws["lbfgs bounds int inf";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist ((0;0W);(0f;1f))]}];
.tst.assert_throws["lbfgs bounds bad type";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist "bad"]}];
.tst.assert_throws["lbfgs bounds 3-tuple";{.opt.lbfgs[f_sq;g_sq;0 0f;enlist[`bounds]!enlist ((0f;1f;2f);(0f;1f))]}];

/ .opt.fit dispatch validation
.tst.assert_throws["fit unknown method";{.opt.fit[f_sq;0 0f;enlist[`method]!enlist `bogus]}];
.tst.assert_throws["fit non-sym method";{.opt.fit[f_sq;0 0f;enlist[`method]!enlist "bfgs"]}];
.tst.assert_throws["fit bad score";{.opt.fit[f_sq;0 0f;enlist[`score]!enlist 123]}];
.tst.assert_throws["fit bad hess";{.opt.fit[f_sq;0 0f;enlist[`hess]!enlist 123]}];
.tst.assert_throws["fit wrong-method opt gtol->lbfgs";{.opt.fit[f_sq;0 0f;`method`gtol!(`lbfgs;1e-5)]}];
.tst.assert_throws["fit wrong-method opt bounds->bfgs";{.opt.fit[f_sq;0 0f;`method`bounds!(`bfgs;(0f;1f))]}];
.tst.assert_throws["fit wrong-method opt ridge->nm";{.opt.fit[f_sq;0 0f;`method`ridge_factor!(`nm;1e-10)]}];

/ Bad callable return types/shapes
.tst.assert_throws["bfgs f returns vector";{.opt.bfgs[{x};g_sq;0 0f;()!()]}];
.tst.assert_throws["bfgs f returns string";{.opt.bfgs[{"bad"};g_sq;0 0f;()!()]}];
.tst.assert_throws["bfgs g wrong len";{.opt.bfgs[f_sq;{enlist 1f};0 0f;()!()]}];
.tst.assert_throws["newton h wrong shape";{.opt.newton[f_sq;g_sq;{enlist 1 2f};0 0f;()!()]}];
.tst.assert_throws["nm f returns vector";{.opt.nm[{x};0 0f;()!()]}];

.tst._hits:0;
f_count_inf:{[f;x] if[first[x]<=0f;.tst._hits+:1;:0w];f x};
f_log_bar:{first[x]-log first x};
r_hit_nw:.opt.newton[f_count_inf[f_log_bar;];{1f-1f%x};{enlist 1f%x*x};enlist 3f;()!()];
.tst.assert["Newton reaches barrier and recovers";(.tst._hits>0) and r_hit_nw`converged];
r_back:.opt.newton[f_log_bar;{1f-1f%x};{enlist 1f%x*x};enlist 3f;`tol`gtol!(2f;1e-10)];
.tst.assert["newton backtracked step below tol still needs gtol";(r_back`converged) and (1<r_back`iterations) and 1e-10>=max abs r_back`gopt];
.tst._hits:0;
r_hit_bf:.opt.bfgs[f_count_inf[f_bar_inf;];g_bar_inf;1 1f;()!()];
.tst.assert["BFGS reaches barrier and recovers";(.tst._hits>0) and r_hit_bf`converged];

.tst.assert_throws["bfgs unbound binary callback";{.opt.bfgs[f_sq;g_sq;0 0f;enlist[`callback]!enlist {[x;y] x+y}]}];

r_nm_inf:.opt.nm[{1f%((first x)%1e308)};enlist 1.75e308;enlist[`maxiter]!enlist 1];
.tst.assert_equal["nm rejects infinite simplex coordinates";r_nm_inf`x;enlist 1.75e308];

f_shift:{d:(first x)-1e12;1e-5*(1f+d)*1f+d};
g_shift:{enlist 2e-5*1f+(first x)-1e12};
r_shift:.opt.lbfgs[f_shift;g_shift;enlist 1e12;enlist[`bounds]!enlist 0 2e12];
.tst.assert["lbfgs projected gradient avoids cancellation";(not r_shift`converged) or 1e-5>=max abs r_shift`gopt];
r_huge_g:.opt.lbfgs[{1e160*sum x*x};{2e160*x};enlist 1f;()!()];
.tst.assert["lbfgs overflow cannot accept stationary step";(not r_huge_g`converged) or r_huge_g[`fval]<1e160];

f_flat:{a:x 0;b:x 1;(0.5*a*a)+b+0.25*b*b*b*b};
g_flat:{a:x 0;b:x 1;(a;1f+b*b*b)};
h_flat:{b:x 1;(1 0f;(0f;3f*b*b))};
r_flat:.opt.newton[f_flat;g_flat;h_flat;1e-10 0f;enlist[`ridge_factor]!enlist 0f];
.tst.assert_approx["newton resolves null space gradient";r_flat`x;0 -1f;1e-8];
r_huge_h:.[.opt.newton;({0.5*1e308*sum x*x};{1e308*x};{enlist enlist 1e308};enlist 1f;()!());{x}];
.tst.assert["newton finite large Hessian";$[99h=type r_huge_h;(r_huge_h`converged) and 1e-8>abs first r_huge_h`x;0b]];

g_noise:{$[0f=first x;enlist 1f;enlist 0n]};
.tst.assert_equal["bfgs rejects missing fallback gradient";@[{(.opt.bfgs[f_noise;g_noise;enlist 0f;()!()])`converged};0;{x}];0b];
.tst.assert_equal["lbfgs rejects missing fallback gradient";@[{(.opt.lbfgs[f_noise;g_noise;enlist 0f;()!()])`converged};0;{x}];0b];

/ Numerical gradients must resolve an interior minimum even when the default step spans the box.
f_offset:{d:(first x)-1000001f;d*d};
r_offset:.opt.lbfgs[f_offset;(::);enlist 1e6;enlist[`bounds]!enlist 1000000 1000002f];
.tst.assert_approx["lbfgs narrow box minimum";r_offset`fval;0f;1e-10];
f_tiny:{if[first[x]<1e-30;'`outside];first x};
r_tiny:.[.opt.lbfgs;(f_tiny;(::);enlist 1e-7;`bounds`pgtol!(1e-30 1e-7;1e-12));{x}];
.tst.assert["lbfgs rounded probe inside tiny box";$[99h=type r_tiny;r_tiny`converged;0b]];
r_eps:.opt.bfgs[{sum x*x};(::);enlist 1f;enlist[`epsilon]!enlist 1e-20];
.tst.assert_approx["bfgs unrepresentable epsilon";r_eps`x;enlist 0f;1e-6];
