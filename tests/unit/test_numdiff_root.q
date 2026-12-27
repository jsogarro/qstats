/ test_numdiff_root.q — Unit and validation tests for Wave 3 .opt functions
/ Covers edge cases, projections, non-convergence flags, and invalid_arg checks.

-1 "\n--- Numdiff & 1D Root/Min Unit & Validation Tests ---";

/ ----- 0. IEEE-754 comparison & validator helpers -----
-1 "\nTesting .opt.{_lt,_le,_eq,_is_fin_int} IEEE-754 & integer edge cases:";

.tst.assert_equal["_lt rejects 0n";(.opt._lt[0n;1f];.opt._lt[1f;0n];.opt._lt[0n;0n];.opt._lt[0n;0w];.opt._lt[-0w;0n]);00000b];
.tst.assert_equal["_le rejects 0n";(.opt._le[0n;1f];.opt._le[1f;0n];.opt._le[0n;0n];.opt._le[0n;0w];.opt._le[-0w;0n]);00000b];
.tst.assert_equal["_eq rejects 0n";(.opt._eq[0n;1f];.opt._eq[1f;0n];.opt._eq[0n;0n];.opt._eq[0n;0w];.opt._eq[-0w;0n]);00000b];

.tst.assert_equal["_eq on infinities";(.opt._eq[0w;0w];.opt._eq[-0w;-0w];.opt._eq[0w;-0w];.opt._eq[0w;1e308];.opt._eq[-0w;-1e308]);11000b];
.tst.assert_equal["_lt on infinities";(.opt._lt[-0w;0w];.opt._lt[0w;0w];.opt._lt[-0w;-0w];.opt._lt[0w;-0w];.opt._lt[1e308;0w];.opt._lt[-0w;-1e308];.opt._lt[0w;1e308];.opt._lt[-1e308;-0w]);10001100b];
.tst.assert_equal["_le on infinities";(.opt._le[0w;0w];.opt._le[-0w;-0w];.opt._le[-0w;0w];.opt._le[0w;-0w];.opt._le[1e308;0w];.opt._le[-0w;-1e308];.opt._le[0w;1e308];.opt._le[1e308;-0w]);11101100b];
.tst.assert_equal["_lt/_le/_eq wide finite";(.opt._lt[-1e308;1e308];.opt._lt[1e308;-1e308];.opt._le[-1e308;1e308];.opt._eq[-1e308;1e308]);1010b];

sub_eps:5e-324;
.tst.assert_equal["_lt/_le/_eq subnormals";(.opt._lt[0f;sub_eps];.opt._lt[sub_eps;0f];.opt._lt[neg sub_eps;0f];.opt._le[0f;sub_eps];.opt._eq[0f;sub_eps];.opt._eq[sub_eps;sub_eps];.opt._eq[1f;1f+1e-14];.opt._lt[1f;1f+1e-14]);10110101b];

.tst.assert_equal["_is_fin_int rejects 1+1e-14";.opt._is_fin_int 1f+1e-14;0b];
.tst.assert_equal["_is_fin_int accepts large long";.opt._is_fin_int 9000000000000000001;1b];
.tst.assert_equal["_is_fin_int accepts 2^53 float";.opt._is_fin_int 9007199254740992f;1b];
.tst.assert_equal["_is_fin_int rejects float > 2^53";.opt._is_fin_int 9007199254740994f;0b];
.tst.assert_equal["_is_fin_int rejects 0W/-0W/0N";(.opt._is_fin_int 0W;.opt._is_fin_int -0W;.opt._is_fin_int 0N);000b];
.tst.assert_equal["_is_fin_int rejects non-numeric";(.opt._is_fin_int 1b;.opt._is_fin_int `a;.opt._is_fin_int "1";.opt._is_fin_int 1 2);0000b];

/ ----- 1. approx_fprime / grad unit & validation -----
-1 "\nTesting .opt.{approx_fprime,grad} edge cases & validation:";

/ Scalar x with scalar f and vector f (forward and centered)
af_sc_fwd:.opt.approx_fprime[{x*x*x};2f;()!()];
.tst.assert["approx_fprime scalar x, scalar f (fwd) type";-9h=type af_sc_fwd];
.tst.assert_approx["approx_fprime scalar x, scalar f (fwd)";af_sc_fwd;12f;1e-5];
.tst.assert_approx["approx_fprime scalar x, scalar f (ctr)";.opt.approx_fprime[{x*x*x};2f;enlist[`centered]!enlist 1b];12f;1e-8];
.tst.assert_approx["grad scalar x, scalar f";.opt.grad[{x*x*x};2f];12f;1e-8];
af_sc_vfwd:.opt.approx_fprime[{(x*x;2f*x)};3f;()!()];
.tst.assert["approx_fprime scalar x, vector f (fwd) type";9h=type af_sc_vfwd];
.tst.assert_approx["approx_fprime scalar x, vector f (fwd)";af_sc_vfwd;6 2f;1e-5];
.tst.assert_approx["approx_fprime scalar x, vector f (ctr)";.opt.approx_fprime[{(x*x;2f*x)};3f;enlist[`centered]!enlist 1b];6 2f;1e-8];
g_sc_v:.opt.grad[{(x*x;2f*x)};3f];
.tst.assert["grad scalar x, vector f type";9h=type g_sc_v];
.tst.assert_approx["grad scalar x, vector f";g_sc_v;6 2f;1e-8];

/ Explicit missing epsilon (::) and 0n use default step
.tst.assert_approx["approx_fprime epsilon=(::)";.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist (::)];2 4f;1e-5];
.tst.assert_approx["approx_fprime epsilon=0n";.opt.approx_fprime[{sum x*x};1 2f;enlist[`epsilon]!enlist 0n];2 4f;1e-5];

/ Integer and mixed numeric vectors promoted to float
.tst.assert_approx["grad integer vector x";.opt.grad[{sum x*x};1 2 3];2 4 6f;1e-8];
.tst.assert_approx["grad mixed numeric vector x";.opt.grad[{sum x*x};(1;2.5;3h)];2 5 6f;1e-8];

/ Projected callable closing over data
f_proj:{[w;x] sum w*x*x}[1 3 5f;];
.tst.assert_approx["grad projected callable";.opt.grad[f_proj;2 1 -1f];4 6 -10f;1e-8];

/ Overflow-safe centered difference and underflow rejection on subnormal epsilon
.tst.assert_approx["approx_fprime centered 1e308 diff overflow-safe";.opt.approx_fprime[{1e308*x};0f;`epsilon`centered!(2f;1b)];1e308;1e295];
.tst.assert_throws["approx_fprime centered subnormal epsilon underflow";{.opt.approx_fprime[{x};0f;`epsilon`centered!(5e-324;1b)]}];
.tst.assert_throws["approx_fprime empty typed non-symbol opts";{.opt.approx_fprime[{x*x};2f;(`long$())!()]}];
.tst.assert_throws["approx_fprime duplicate opts keys";{.opt.approx_fprime[{x*x};2f;`centered`centered!(0b;"bad")]}];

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
.tst.assert_throws["approx_fprime scalar x with vector epsilon";{.opt.approx_fprime[{x*x};2f;enlist[`epsilon]!enlist 1e-4 1e-4]}];
.tst.assert_throws["approx_fprime identity null f (::)";{.opt.approx_fprime[(::);1 2f;()!()]}];
.tst.assert_throws["approx_fprime mid-stencil NaN scalar";{.opt.approx_fprime[{$[x>2f;0n;x*x]};2f;()!()]}];
.tst.assert_throws["approx_fprime mid-stencil NaN vector";{.opt.approx_fprime[{$[(x 0)>1f;1 0n;x*x]};1 2f;()!()]}];
.tst.assert_throws["approx_fprime mid-stencil output length change";{.opt.approx_fprime[{$[(x 0)>1f;1 2 3f;1 2f]};1 2f;()!()]}];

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

/ Scalar x returns 1x1 matrix and scalar float grad
h_sc:.opt.hess[{x*x*x};2f];
.tst.assert_approx["hess scalar x returns 1x1";raze h_sc;enlist 12f;1e-5];
.tst.assert_equal["hess scalar x shape";(type h_sc;type first h_sc;count h_sc;count first h_sc);(0h;9h;1;1)];

h1_sc:.opt.approx_hess1[{x*x*x};2f;()!()];
.tst.assert_equal["approx_hess1 scalar x shape";(type h1_sc;type first h1_sc;count h1_sc;count first h1_sc);(0h;9h;1;1)];
.tst.assert_approx["approx_hess1 scalar x value";raze h1_sc;enlist 12f;1e-4];
rg1_sc:.opt.approx_hess1[{x*x*x};2f;enlist[`return_grad]!enlist 1b];
.tst.assert_equal["approx_hess1 scalar x return_grad hess shape";(type rg1_sc`hess;type first rg1_sc`hess;count rg1_sc`hess;count first rg1_sc`hess);(0h;9h;1;1)];
.tst.assert["approx_hess1 scalar x return_grad scalar grad type";-9h=type rg1_sc`grad];
.tst.assert_approx["approx_hess1 scalar x return_grad grad";rg1_sc`grad;12f;1e-4];

h2_sc:.opt.approx_hess2[{x*x*x};2f;()!()];
.tst.assert_equal["approx_hess2 scalar x shape";(type h2_sc;type first h2_sc;count h2_sc;count first h2_sc);(0h;9h;1;1)];
.tst.assert_approx["approx_hess2 scalar x value";raze h2_sc;enlist 12f;1e-4];
rg2_sc:.opt.approx_hess2[{x*x*x};2f;enlist[`return_grad]!enlist 1b];
.tst.assert_equal["approx_hess2 scalar x return_grad hess shape";(type rg2_sc`hess;type first rg2_sc`hess;count rg2_sc`hess;count first rg2_sc`hess);(0h;9h;1;1)];
.tst.assert["approx_hess2 scalar x return_grad scalar grad type";-9h=type rg2_sc`grad];
.tst.assert_approx["approx_hess2 scalar x return_grad grad";rg2_sc`grad;12f;1e-4];

/ approx_hess1/2 return_grad shape and combined epsilon + return_grad:1b
rg1:.opt.approx_hess1[f_q2;1 2f;enlist[`return_grad]!enlist 1b];
.tst.assert_equal["approx_hess1 return_grad keys";asc key rg1;asc `hess`grad];
rg2:.opt.approx_hess2[f_q2;1 2f;enlist[`return_grad]!enlist 1b];
.tst.assert_equal["approx_hess2 return_grad keys";asc key rg2;asc `hess`grad];
rg1_ce:.opt.approx_hess1[f_q2;1 2f;`epsilon`return_grad!(1e-4;1b)];
.tst.assert_approx["approx_hess1 epsilon+return_grad hess";raze rg1_ce`hess;4 3 3 10f;1e-5];
.tst.assert_approx["approx_hess1 epsilon+return_grad grad";rg1_ce`grad;10 23f;1e-3];
rg2_ce:.opt.approx_hess2[f_q2;1 2f;`epsilon`return_grad!(1e-4;1b)];
.tst.assert_approx["approx_hess2 epsilon+return_grad hess";raze rg2_ce`hess;4 3 3 10f;1e-5];
.tst.assert_approx["approx_hess2 epsilon+return_grad grad";rg2_ce`grad;10 23f;1e-3];

/ approx_hess2 left-to-right numerator parity with statsmodels on (x-1)^2 at 0
.tst.assert_approx["approx_hess2 (x-1)^2 statsmodels parity";first first .opt.approx_hess2[{(x-1f)*x-1f};0f;()!()];1.999511060180278;1e-9];

/ Hessian staged division avoids (hv ii)*hv jj overflow and underflow
.tst.assert["approx_hess1 default-step x=1e160 no denom overflow";1e-163>abs (first first .opt.approx_hess1[{x*log x};1e160;()!()])-1e-160];
.tst.assert["approx_hess2 default-step x=1e160 no denom overflow";1e-163>abs (first first .opt.approx_hess2[{x*log x};1e160;()!()])-1e-160];
.tst.assert["approx_hess3 default-step x=1e160 no denom overflow";1e-164>abs (first first .opt.approx_hess3[{x*log x};1e160;()!()])-1e-160];
.tst.assert_approx["approx_hess1 eps=1e155 no denom overflow";first first .opt.approx_hess1[{(0.001*x)*x};0f;enlist[`epsilon]!enlist 1e155];0.002;1e-12];
.tst.assert_approx["approx_hess2 eps=1e155 no denom overflow";first first .opt.approx_hess2[{(0.001*x)*x};0f;enlist[`epsilon]!enlist 1e155];0.002;1e-12];
.tst.assert_approx["approx_hess3 eps=1e155 no denom overflow";first first .opt.approx_hess3[{(0.001*x)*x};0f;enlist[`epsilon]!enlist 1e155];0.002;1e-12];
.tst.assert_equal["approx_hess1 eps=1e-163 linear zero";first first .opt.approx_hess1[{x};0f;enlist[`epsilon]!enlist 1e-163];0f];
.tst.assert_equal["approx_hess2 eps=1e-163 linear zero";first first .opt.approx_hess2[{x};0f;enlist[`epsilon]!enlist 1e-163];0f];
.tst.assert_equal["approx_hess3 eps=1e-163 linear zero";first first .opt.approx_hess3[{x};0f;enlist[`epsilon]!enlist 1e-163];0f];
.tst.assert["approx_hess1 eps=1e-163 scaled quadratic";1e190>abs (first first .opt.approx_hess1[{d:1e100*x;d*d};0f;enlist[`epsilon]!enlist 1e-163])-2e200];
.tst.assert["approx_hess3 eps=1e-163 scaled quadratic";1e190>abs (first first .opt.approx_hess3[{d:1e100*x;d*d};0f;enlist[`epsilon]!enlist 1e-163])-2e200];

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

/ Exact key-set and field types on return dict
.tst.assert_equal["brent dict keys";key r_huge;`x`fval`converged`iterations`message];
.tst.assert_equal["brent dict field types";type each value r_huge;(-9h;-9h;-1h;-7h;10h)];

/ Custom xtol and rtol (mutation-killing: coarse tolerances stop early with large residual)
r_ctol:.opt.brent[{(x*x*x)-x+2f};1f;2f;`xtol`rtol!(1e-8;1e-8)];
.tst.assert_equal["brent custom xtol/rtol converged";r_ctol`converged;1b];
.tst.assert_approx["brent custom xtol/rtol x";r_ctol`x;1.5213797068;1e-7];
r_rtol_dflt:.opt.brent[{atan[x-1000f]-0.5};0f;2000f;()!()];
r_rtol_coarse:.opt.brent[{atan[x-1000f]-0.5};0f;2000f;enlist[`rtol]!enlist 1e-2];
.tst.assert_equal["brent coarse rtol converged";r_rtol_coarse`converged;1b];
.tst.assert["brent coarse rtol stops earlier than default";(r_rtol_coarse`iterations)<r_rtol_dflt`iterations];
.tst.assert["brent coarse rtol leaves coarse residual";1e-3<abs r_rtol_coarse`fval];
r_xtol_coarse:.opt.brent[{(x*x*x)-x+2f};1f;2f;enlist[`xtol]!enlist 1e-1];
.tst.assert_equal["brent coarse xtol converged";r_xtol_coarse`converged;1b];
.tst.assert["brent coarse xtol stops in <=4 iters";4>=r_xtol_coarse`iterations];
.tst.assert["brent coarse xtol leaves coarse residual";1e-3<abs r_xtol_coarse`fval];

/ Signed float infinity +-0w at endpoint and interior
r_infp:.opt.brent[{(exp 1000f*x)-2f};0f;1f;()!()];
.tst.assert_equal["brent +0w endpoint converged";r_infp`converged;1b];
.tst.assert_approx["brent +0w endpoint x";r_infp`x;(log 2f)%1000f;1e-10];
r_infi:.opt.brent[{(exp 10000f*x)-2f};0f;1f;()!()];
.tst.assert_equal["brent +0w interior converged";r_infi`converged;1b];
.tst.assert_approx["brent +0w interior x";r_infi`x;(log 2f)%10000f;1e-10];
r_infm:.opt.brent[{(log x)+1f};0f;1f;()!()];
.tst.assert_equal["brent -0w endpoint converged";r_infm`converged;1b];
.tst.assert_approx["brent -0w endpoint x";r_infm`x;exp -1f;1e-10];

/ IQI scaling prevents overflow (|f| ~ 1e120) and underflow (|f| ~ 1e-120)
r_iqi_hi:.opt.brent[{1e120*((x*x*x)-x+2f)};1f;2f;()!()];
.tst.assert_equal["brent |f|~1e120 converged";r_iqi_hi`converged;1b];
.tst.assert_approx["brent |f|~1e120 x";r_iqi_hi`x;1.5213797068;1e-10];
r_iqi_lo:.opt.brent[{1e-120*((x*x*x)-x+2f)};1f;2f;()!()];
.tst.assert_equal["brent |f|~1e-120 converged";r_iqi_lo`converged;1b];
.tst.assert_approx["brent |f|~1e-120 x";r_iqi_lo`x;1.5213797068;1e-10];

/ Extreme x-scale (s=1e-170, s=1e170) keeps IQI superlinear without dblk*dpre overflow/underflow
brent_sc_root:1.5213797068045676;
r_xsc_lo:.opt.brent[{[s;x] u:x%s; (u*u*u)-u+2f}[1e-170;];1e-170;2e-170;enlist[`xtol]!enlist 1e-185];
.tst.assert_equal["brent x-scale 1e-170 converged";r_xsc_lo`converged;1b];
.tst.assert["brent x-scale 1e-170 superlinear (<=10 iters)";10>=r_xsc_lo`iterations];
.tst.assert["brent x-scale 1e-170 accurate root";1e-10>abs ((r_xsc_lo`x)-1e-170*brent_sc_root)%1e-170*brent_sc_root];
r_xsc_hi:.opt.brent[{[s;x] u:x%s; (u*u*u)-u+2f}[1e170;];1e170;2e170;enlist[`xtol]!enlist 1e155];
.tst.assert_equal["brent x-scale 1e170 converged";r_xsc_hi`converged;1b];
.tst.assert["brent x-scale 1e170 superlinear (<=10 iters)";10>=r_xsc_hi`iterations];
.tst.assert["brent x-scale 1e170 accurate root";1e-10>abs ((r_xsc_hi`x)-1e170*brent_sc_root)%1e170*brent_sc_root];

/ Extreme bracket [-1e308; 1e308] avoids hi - lo overflow
r_wide:.opt.brent[{x-1f};-1e308;1e308;()!()];
.tst.assert_equal["brent wide bracket converged";r_wide`converged;1b];
.tst.assert_approx["brent wide bracket x";r_wide`x;1f;1e-10];
.tst.assert_equal["brent converged message";r_wide`message;"converged"];

/ Extreme secant ratio (|fcur| << |fpre|) avoids underflow in fcur%fs
r_sec_under:.opt.brent[{x-1e-100};0f;1e300;enlist[`xtol]!enlist 1e-110];
.tst.assert_equal["brent extreme secant converged";r_sec_under`converged;1b];
.tst.assert["brent extreme secant fast (<=5 iters)";5>=r_sec_under`iterations];
.tst.assert["brent extreme secant root accuracy";1e-108>abs (r_sec_under`x)-1e-100];

/ Subnormal brackets converge without pre-halving oscillation
r_sub1:.opt.brent[{x};-5e-324;5e-324;enlist[`xtol]!enlist 5e-324];
.tst.assert_equal["brent subnormal [-u,u] converged";r_sub1`converged;1b];
.tst.assert_equal["brent subnormal [-u,u] root";r_sub1`x;0f];
r_sub2:.opt.brent[{$[x<7.5e-324;-1f;1f]};5e-324;1.5e-323;enlist[`xtol]!enlist 1e-323];
.tst.assert_equal["brent subnormal [u,3u] converged";r_sub2`converged;1b];
.tst.assert_equal["brent subnormal [u,3u] root";r_sub2`x;1e-323];

/ Negative bracket with negative root
r_neg:.opt.brent[{x+3.5};-10f;-1f;()!()];
.tst.assert_equal["brent negative bracket converged";r_neg`converged;1b];
.tst.assert_approx["brent negative bracket x";r_neg`x;-3.5;1e-10];

/ Projected callable
r_bproj:.opt.brent[{[c;x] (x*x)-c}[7f;];2f;3f;()!()];
.tst.assert_approx["brent projected callable";r_bproj`x;sqrt 7f;1e-11];

/ Non-convergence returns converged:0b without throwing
r_nc0:.opt.brent[{(x*x*x)-x+2f};1f;2f;enlist[`maxiter]!enlist 0];
.tst.assert_equal["brent maxiter=0 converged=0b";r_nc0`converged;0b];
.tst.assert_equal["brent maxiter=0 iterations=0";r_nc0`iterations;0];
.tst.assert_equal["brent maxiter=0 message";r_nc0`message;"maximum iterations reached"];

r_nc1:.opt.brent[{(x*x*x)-x+2f};1f;2f;enlist[`maxiter]!enlist 1];
.tst.assert_equal["brent maxiter=1 converged=0b";r_nc1`converged;0b];
.tst.assert_equal["brent maxiter=1 iterations=1";r_nc1`iterations;1];
.tst.assert_equal["brent maxiter=1 message";r_nc1`message;"maximum iterations reached"];

/ Interior non-finite evaluation returns converged:0b, fval:0n, exact message
r_bnan:.opt.brent[{$[x=0f;-1f;x=2f;1f;0n]};0f;2f;()!()];
.tst.assert_equal["brent interior NaN converged=0b";r_bnan`converged;0b];
.tst.assert["brent interior NaN fval is 0n";null r_bnan`fval];
.tst.assert_equal["brent interior NaN message";r_bnan`message;"non-finite function value"];

/ Validation errors for brent
.tst.assert_throws["brent same sign";{.opt.brent[{1f+x*x};-1f;1f;()!()]}];
.tst.assert_throws["brent equal bounds non-root";{.opt.brent[{x-2f};1f;1f;()!()]}];
.tst.assert_throws["brent null lo";{.opt.brent[{x};0n;1f;()!()]}];
.tst.assert_throws["brent inf hi";{.opt.brent[{x};-1f;0w;()!()]}];
.tst.assert_throws["brent int inf 0W hi";{.opt.brent[{x};-1f;0W;()!()]}];
.tst.assert_throws["brent vector lo";{.opt.brent[{x};-1 0f;1f;()!()]}];
.tst.assert_throws["brent non-callable f";{.opt.brent[`foo;-1f;1f;()!()]}];
.tst.assert_throws["brent unknown opt key";{.opt.brent[{x};-1f;1f;enlist[`bogus]!enlist 1]}];
.tst.assert["brent non-symbol opts keys";(.tst._throws_msg {.opt.brent[{x};-1f;1f;(enlist 1)!enlist 2]}) like "invalid_arg: opts keys must be symbols*"];
.tst.assert_throws["brent xtol <= 0";{.opt.brent[{x};-1f;1f;enlist[`xtol]!enlist 0f]}];
.tst.assert_throws["brent rtol < 0";{.opt.brent[{x};-1f;1f;enlist[`rtol]!enlist -1e-12]}];
.tst.assert_throws["brent rtol = 0";{.opt.brent[{x};-1f;1f;enlist[`rtol]!enlist 0f]}];
.tst.assert_throws["brent rtol < 4*eps";{.opt.brent[{x};-1f;1f;enlist[`rtol]!enlist 3f*.opt._EPS]}];
.tst.assert["brent rtol fuzzy boundary < 4*eps";(.tst._throws_msg {.opt.brent[{x};-1f;1f;enlist[`rtol]!enlist (4f*.opt._EPS)*1f-1e-14]})~"invalid_arg: rtol must be >= 4*eps"];
.tst.assert_throws["brent maxiter < 0";{.opt.brent[{x};-1f;1f;enlist[`maxiter]!enlist -1]}];
.tst.assert_throws["brent non-int maxiter";{.opt.brent[{x};-1f;1f;enlist[`maxiter]!enlist 1.5]}];
.tst.assert_throws["brent maxiter 1+1e-14";{.opt.brent[{x};-1f;1f;enlist[`maxiter]!enlist 1f+1e-14]}];
.tst.assert_throws["brent NaN at endpoint lo";{.opt.brent[{$[x<0f;0n;x-1f]};-1f;2f;()!()]}];
.tst.assert_throws["brent NaN at endpoint hi";{.opt.brent[{$[x>1f;0n;x-1f]};-1f;2f;()!()]}];
.tst.assert_throws["brent int inf 0W at endpoint lo";{.opt.brent[{$[x<0f;0W;x-1f]};-1f;2f;()!()]}];
.tst.assert_throws["brent int inf 0W at endpoint hi";{.opt.brent[{$[x>1f;0W;x-1f]};-1f;2f;()!()]}];
.tst.assert_throws["brent empty typed non-symbol opts";{.opt.brent[{x};-1f;1f;(`long$())!()]}];
.tst.assert_throws["brent duplicate opts keys";{.opt.brent[{x-0.5};0f;1f;`xtol`xtol!(1e-5;-1f)]}];
.tst.assert_throws["brent interior string callback";{.opt.brent[{$[x=0f;-1f;x=2f;1f;"bad"]};0f;2f;()!()]}];
.tst.assert_throws["brent interior vector callback";{.opt.brent[{$[x=0f;-1f;x=2f;1f;1 2f]};0f;2f;()!()]}];

/ ----- 4. brentq_expanding unit & validation -----
-1 "\nTesting .opt.brentq_expanding edge cases & validation:";

/ Function returning 0n at initial start_low=-1f (domain x > 0)
r_bqe_nan:.opt.brentq_expanding[{(log x)-1f};`low`start_upp!(0.01;2f)];
.tst.assert_approx["brentq_expanding domain-restricted log";r_bqe_nan;exp 1f;1e-5];

/ Fixed low=0.1 avoids the x<=0 NaN domain while expanding right to root
r_bqe_probe:.opt.brentq_expanding[{$[x<=0f;0n;(x*x)-4f]};`low`start_upp!(0.1;1f)];
.tst.assert_approx["brentq_expanding with fixed low";r_bqe_probe;2f;1e-5];

/ NaN at sl=-1 with low=0n triggers the 0.25/0.5/0.75 probe and expands right to root
r_bqe_nan_probe:.opt.brentq_expanding[{$[x<=-0.9;0n;x-15f]};`low`start_upp!(0n;1f)];
.tst.assert_approx["brentq_expanding NaN sl probe";r_bqe_nan_probe;15f;1e-5];

/ NaN at su=1 with upp=0n triggers interior upper 0.25/0.5/0.75 probe and expands left to root
r_bqe_nan_upp:.opt.brentq_expanding[{$[x>=0.9;0n;x+15f]};`upp`start_low!(0n;-1f)];
.tst.assert_approx["brentq_expanding NaN su interior probe";r_bqe_nan_upp;-15f;1e-5];
/ Domain-restricted lower endpoint with root inside (0, 1) retains valid probed endpoint
r_bqe_lo_retain:.opt.brentq_expanding[{$[x>0f;x-0.75;0n]};()!()];
.tst.assert_approx["brentq_expanding lower probe retained for brent";r_bqe_lo_retain;0.75;1e-5];
/ Tiny-scale already-bracketed function does not trigger symmetry heuristic
r_bqe_tiny:.opt.brentq_expanding[{1e-18*x+0.5};()!()];
.tst.assert_approx["brentq_expanding tiny opposite-sign bracket";r_bqe_tiny;-0.5;1e-5];
/ Fixed upper bound is respected (never returns root outside upp)
.tst.assert_throws["brentq_expanding fixed upp not violated";{.opt.brentq_expanding[{(exp x-50f)-1f};enlist[`upp]!enlist 1f]}];
/ Upper-probe all-NaN failure branch (valid f_low, all 3 interior upper probes 0n)
.tst.assert["brentq_expanding upper probe all-NaN throws";(.tst._throws_msg {.opt.brentq_expanding[{$[x<=-0.9;x-1f;0n]};`upp`start_low!(0n;-1f)]}) like "invalid_arg: could not determine whether function is increasing*"];

/ Projected callable
r_bqe_proj:.opt.brentq_expanding[{[target;x] x-target}[77.5;];()!()];
.tst.assert_approx["brentq_expanding projected callable";r_bqe_proj;77.5;1e-5];

/ Slowly-varying initial bracket (diff 2e-14 < q fuzzy tol 1.1e-13) still detects increasing
r_bqe_exact_lt:.opt.brentq_expanding[{$[x<=1f;-1f+1e-14*x;x-5f]};()!()];
.tst.assert_approx["brentq_expanding exact float lt";r_bqe_exact_lt;5f;1e-5];
/ Exact factor > 1 check accepts 1+1e-14 (defeats q fuzzy >)
.tst.assert_approx["brentq_expanding exact factor 1+1e-14 accepted";.opt.brentq_expanding[{x-0.5};enlist[`factor]!enlist 1f+1e-14];0.5;1e-5];
/ Fuzzy boundary: upp > start_low within q fuzzy tol succeeds
.tst.assert_approx["brentq_expanding upp > start_low by 1e-14";.opt.brentq_expanding[{x+2f+0.5e-14};`upp`start_low!(-2f;-2f-1e-14)];neg 2f+0.5e-14;1e-12];

/ start_low=0 and start_upp=0 edge cases (including roots inside initial bracket and reversed/decreasing)
.tst.assert_approx["brentq_expanding start_low=0";.opt.brentq_expanding[{x-5f};enlist[`start_low]!enlist 0f];5f;1e-5];
.tst.assert_approx["brentq_expanding start_upp=0";.opt.brentq_expanding[{x+5f};enlist[`start_upp]!enlist 0f];-5f;1e-5];
.tst.assert_approx["brentq_expanding start_low=0 root at 0.5";.opt.brentq_expanding[{x-0.5};enlist[`start_low]!enlist 0f];0.5;1e-5];
.tst.assert_approx["brentq_expanding start_low=0 root at 0";.opt.brentq_expanding[{x};enlist[`start_low]!enlist 0f];0f;1e-5];
.tst.assert_approx["brentq_expanding start_low=0 decreasing root at 0.5";.opt.brentq_expanding[{0.5-x};enlist[`start_low]!enlist 0f];0.5;1e-5];
.tst.assert_approx["brentq_expanding start_upp=0 root at -0.5";.opt.brentq_expanding[{x+0.5};enlist[`start_upp]!enlist 0f];-0.5;1e-5];
.tst.assert_approx["brentq_expanding upp=1 start_low=0 decreasing";.opt.brentq_expanding[{0.5-x};`upp`start_low!(1f;0f)];0.5;1e-5];
.tst.assert_approx["brentq_expanding low=-1 start_upp=0 increasing";.opt.brentq_expanding[{x+0.5};`low`start_upp!(-1f;0f)];-0.5;1e-5];
.tst.assert_throws["brentq_expanding unbracketable start_low=0";{.opt.brentq_expanding[{x+5f};enlist[`start_low]!enlist 0f]}];

/ Large |low|, |upp| >= 2^53 (ULP > 1) and wide-bound NaN probe without su-sl overflow
r_bqe_big_lo:.opt.brentq_expanding[{x-2e16};enlist[`low]!enlist 1e16];
.tst.assert["brentq_expanding low=1e16 (>=2^53)";1e-10>abs (r_bqe_big_lo-2e16)%2e16];
r_bqe_big_hi:.opt.brentq_expanding[{x+2e16};enlist[`upp]!enlist -1e16];
.tst.assert["brentq_expanding upp=-1e16 (>=2^53)";1e-10>abs (r_bqe_big_hi+2e16)%2e16];
r_bqe_wide_nan:.opt.brentq_expanding[{$[(x<-0.5e308) or x>1.7e308;0n;x-1.2e308]};`start_low`start_upp`factor!(-1e308;0.9e308;1.5)];
.tst.assert["brentq_expanding wide-bound NaN probe";1e-10>abs (r_bqe_wide_nan-1.2e308)%1.2e308];

/ +-0w parity during bracket expansion
.tst.assert_approx["brentq_expanding exp(x)-1e50 +0w";.opt.brentq_expanding[{(exp x)-1e50};enlist[`increasing]!enlist 1b];log 1e50;1e-4];
.tst.assert_approx["brentq_expanding log(x)+1 low=0 -0w";.opt.brentq_expanding[{(log x)+1f};`low`start_upp!(0f;2f)];exp -1f;1e-5];

/ full_output:1b returns converged:0b dict on maxiter_bq exhaustion; full_output:0b throws
r_bqe_nc:.opt.brentq_expanding[{(x*x*x)-x+2f};`low`upp`maxiter_bq`full_output!(1f;2f;2;1b)];
.tst.assert_equal["brentq_expanding maxiter_bq=2 full_output converged=0b";r_bqe_nc`converged;0b];
.tst.assert_throws["brentq_expanding maxiter_bq=2 scalar throws";{.opt.brentq_expanding[{(x*x*x)-x+2f};`low`upp`maxiter_bq!(1f;2f;2)]}];
.tst.assert_throws["brentq_expanding interior NaN scalar throws";{.opt.brentq_expanding[{$[x=0f;-1f;x=2f;1f;0n]};`low`upp!(0f;2f)]}];

/ Validation errors for brentq_expanding
.tst.assert_throws["brentq_expanding start_low > 0";{.opt.brentq_expanding[{x-5f};enlist[`start_low]!enlist 1f]}];
.tst.assert_throws["brentq_expanding start_upp < 0";{.opt.brentq_expanding[{x-5f};enlist[`start_upp]!enlist -1f]}];
.tst.assert_throws["brentq_expanding low > upp";{.opt.brentq_expanding[{x-5f};`low`upp!(5f;1f)]}];
.tst.assert["brentq_expanding low > upp fuzzy boundary";(.tst._throws_msg {.opt.brentq_expanding[{x-5f};`low`upp!(1f+1e-14;1f)]}) like "invalid_arg: low must be <= upp*"];
.tst.assert_throws["brentq_expanding upp < start_low";{.opt.brentq_expanding[{x+10f};`upp`start_low!(-5f;-2f)]}];
.tst.assert["brentq_expanding upp < start_low fuzzy boundary";(.tst._throws_msg {.opt.brentq_expanding[{x+10f};`upp`start_low!(-2f;-2f+1e-14)]}) like "invalid_arg: start_low must be < start_upp*"];
.tst.assert_throws["brentq_expanding factor <= 1";{.opt.brentq_expanding[{x-5f};enlist[`factor]!enlist 1f]}];
.tst.assert["brentq_expanding factor 1-1e-14 exact msg";(.tst._throws_msg {.opt.brentq_expanding[{x-0.5};enlist[`factor]!enlist 1f-1e-14]}) like "invalid_arg: factor must be > 1*"];
.tst.assert["brentq_expanding max_it=1 unbracketed";(.tst._throws_msg {.opt.brentq_expanding[{x-1000f};`max_it`factor!(1;2f)]}) like "invalid_arg:*"];
bqe_nan2_msg:.tst._throws_msg {.opt.brentq_expanding[{0n};`increasing`max_it!(1b;0)]};
.tst.assert["brentq_expanding max_it=0 dual-NaN bounds";(bqe_nan2_msg like "invalid_arg:*") and bqe_nan2_msg like "*NaN function values at both bounds*"];
.tst.assert_throws["brentq_expanding xtol <= 0";{.opt.brentq_expanding[{x-5f};enlist[`xtol]!enlist 0f]}];
.tst.assert_throws["brentq_expanding max_it < 0";{.opt.brentq_expanding[{x-5f};enlist[`max_it]!enlist -1]}];
.tst.assert_throws["brentq_expanding maxiter_bq < 1";{.opt.brentq_expanding[{x-5f};enlist[`maxiter_bq]!enlist 0]}];
.tst.assert_throws["brentq_expanding invalid increasing";{.opt.brentq_expanding[{x-5f};enlist[`increasing]!enlist 2]}];
.tst.assert_throws["brentq_expanding invalid full_output";{.opt.brentq_expanding[{x-5f};enlist[`full_output]!enlist 1]}];
.tst.assert_throws["brentq_expanding unknown opt";{.opt.brentq_expanding[{x-5f};enlist[`bogus]!enlist 1]}];
.tst.assert_throws["brentq_expanding non-callable f";{.opt.brentq_expanding[42;()!()]}];
.tst.assert_throws["brentq_expanding all-NaN f";{.opt.brentq_expanding[{0n};()!()]}];
.tst.assert_throws["brentq_expanding constant +0w f";{.opt.brentq_expanding[{0w};()!()]}];
.tst.assert_throws["brentq_expanding non-numeric callback";{.opt.brentq_expanding[{"bad"};()!()]}];
bqe_ovf_msg:.tst._throws_msg {.opt.brentq_expanding[{1f+exp x};enlist[`max_it]!enlist 400]};
.tst.assert["brentq_expanding rootless overflow message";(bqe_ovf_msg like "invalid_arg:*") and bqe_ovf_msg like "*failed to bracket root*"];

/ ----- 5. min1 unit & validation -----
-1 "\nTesting .opt.min1 edge cases & validation:";

/ Equal bounds lo = hi (including lo=hi=0.9 domain-clamped and maxiter=1)
r_m1eq:.opt.min1[{(x-1f)*x-1f};2f;2f;()!()];
.tst.assert_equal["min1 equal bounds converged";r_m1eq`converged;1b];
.tst.assert_equal["min1 equal bounds message";r_m1eq`message;"converged"];
.tst.assert_approx["min1 equal bounds x";r_m1eq`x;2f;1e-12];
.tst.assert_approx["min1 equal bounds fval";r_m1eq`fval;1f;1e-12];
r_m1eq09:.opt.min1[{sqrt 0.9-x};0.9;0.9;()!()];
.tst.assert_equal["min1 equal bounds 0.9 exact domain";r_m1eq09`converged;1b];
.tst.assert_equal["min1 equal bounds 0.9 exact x";r_m1eq09`x;0.9];
.tst.assert_equal["min1 equal bounds 0.9 exact fval";r_m1eq09`fval;0f];
r_m1eq1:.opt.min1[{(x-1f)*x-1f};2f;2f;enlist[`maxiter]!enlist 1];
.tst.assert_equal["min1 equal bounds maxiter=1 converged";r_m1eq1`converged;1b];
.tst.assert_equal["min1 equal bounds maxiter=1 iterations";r_m1eq1`iterations;1];

/ Tight xatol and projected callable
r_m1proj:.opt.min1[{[c;x] d:x-c; d*d}[1.234567;];0f;3f;enlist[`xatol]!enlist 1e-12];
.tst.assert_equal["min1 tight xatol converged";r_m1proj`converged;1b];
.tst.assert_approx["min1 tight xatol x";r_m1proj`x;1.234567;1e-9];
.tst.assert_equal["min1 dict keys";key r_m1proj;`x`fval`converged`iterations`message];
.tst.assert_equal["min1 dict field types";type each value r_m1proj;(-9h;-9h;-1h;-7h;10h)];
/ Well-conditioned non-quadratic with min at x*=0 kills default xatol=1e-8 mutant
r_m1_tight:.opt.min1[{((exp x)+x*x)-x};-0.3;0.5;enlist[`xatol]!enlist 1e-12];
.tst.assert_equal["min1 tight xatol asymmetric converged";r_m1_tight`converged;1b];
.tst.assert["min1 tight xatol asymmetric accuracy";1e-10>abs r_m1_tight`x];
r_m1_coarse:.opt.min1[{d:x+2f; d*d};0f;5f;enlist[`xatol]!enlist 1e-2];
.tst.assert_equal["min1 coarse xatol converged";r_m1_coarse`converged;1b];
.tst.assert["min1 coarse xatol stops early";20>r_m1_coarse`iterations];
.tst.assert["min1 coarse xatol leaves coarse x";1e-4<r_m1_coarse`x];

/ Scaled parabolic fit handles extreme overflow ([-1e260;1e260]) and underflow ([0;1e-100])
r_m1_par_hi:.opt.min1[{d:(1e-120*x)-1e-120;d*d};-1e260;1e260;()!()];
.tst.assert_equal["min1 scaled parabolic [-1e260;1e260] converged";r_m1_par_hi`converged;1b];
.tst.assert_approx["min1 scaled parabolic [-1e260;1e260] x";r_m1_par_hi`x;1f;1e-5];
r_m1_par_lo:.opt.min1[{d:x-3.7e-101;d*d};0f;1e-100;enlist[`xatol]!enlist 1e-112];
.tst.assert_equal["min1 scaled parabolic [0;1e-100] converged";r_m1_par_lo`converged;1b];
.tst.assert["min1 scaled parabolic [0;1e-100] fast (<=12 evals)";12>=r_m1_par_lo`iterations];
.tst.assert["min1 scaled parabolic [0;1e-100] root accuracy";1e-109>abs (r_m1_par_lo`x)-3.7e-101];

/ Subnormal bracket converges without pre-halving oscillation
r_m1_sub:.opt.min1[{neg x};0f;1.5e-323;enlist[`xatol]!enlist 5e-324];
.tst.assert_equal["min1 subnormal [0;3u] converged";r_m1_sub`converged;1b];
.tst.assert_equal["min1 subnormal [0;3u] x";r_m1_sub`x;1e-323];

/ Negative bracket and extreme wide brackets
r_m1neg:.opt.min1[{d:x+3.7; d*d};-10f;-1f;()!()];
.tst.assert_equal["min1 negative bracket converged";r_m1neg`converged;1b];
.tst.assert_approx["min1 negative bracket x";r_m1neg`x;-3.7;1e-6];

r_m1wide:.opt.min1[{abs x-1f};-1e308;1e308;enlist[`maxiter]!enlist 2000];
.tst.assert_equal["min1 wide [-1e308;1e308] converged";r_m1wide`converged;1b];
.tst.assert_approx["min1 wide [-1e308;1e308] x";r_m1wide`x;1f;1e-6];
/ Extreme-bracket golden-section ee overflow branches (both left and right)
r_m1_gld_r:.opt.min1[{neg x};-1e308;1e308;enlist[`maxiter]!enlist 5];
.tst.assert_equal["min1 golden-section right ee overflow finite";0w>abs r_m1_gld_r`x;1b];
r_m1_gld_l:.opt.min1[{x};-1e308;1e308;enlist[`maxiter]!enlist 5];
.tst.assert_equal["min1 golden-section left ee overflow finite";0w>abs r_m1_gld_l`x;1b];

r_m1sqw:.opt.min1[{(x-1f)*x-1f};-1e150;1e150;()!()];
.tst.assert_equal["min1 parabolic overflow [-1e150;1e150] converged";r_m1sqw`converged;1b];
.tst.assert_approx["min1 parabolic overflow [-1e150;1e150] x";r_m1sqw`x;1f;1e-5];

/ Non-convergence when maxiter is tiny (including maxiter=1 on lo < hi)
m1_cnt:0;
r_m1nc1:.opt.min1[{m1_cnt+:1; x*x};0f;5f;enlist[`maxiter]!enlist 1];
.tst.assert_equal["min1 maxiter=1 eval count=1";m1_cnt;1];
.tst.assert_equal["min1 maxiter=1 iterations=1";r_m1nc1`iterations;1];
.tst.assert_equal["min1 maxiter=1 converged=0b";r_m1nc1`converged;0b];
r_m1nc:.opt.min1[{d:x-2.3; d*d};0f;5f;enlist[`maxiter]!enlist 2];
.tst.assert_equal["min1 maxiter=2 converged=0b";r_m1nc`converged;0b];
.tst.assert_equal["min1 maxiter=2 iterations=2";r_m1nc`iterations;2];
.tst.assert_equal["min1 maxiter=2 message";r_m1nc`message;"maximum iterations reached"];

/ NaN and infinite objective values return converged:0b (initial and mid-loop)
r_m1nan:.opt.min1[{0n};0f;1f;()!()];
.tst.assert_equal["min1 NaN objective converged=0b";r_m1nan`converged;0b];
.tst.assert_equal["min1 NaN objective message";r_m1nan`message;"non-finite function value"];
r_m1inf:.opt.min1[{0w};0f;1f;()!()];
.tst.assert_equal["min1 Inf objective converged=0b";r_m1inf`converged;0b];
.tst.assert_equal["min1 Inf objective message";r_m1inf`message;"non-finite function value"];
r_m1mid_nan:.opt.min1[{$[(x>1.5) and x<2.5;(x-3.5)*x-3.5;0n]};0f;5f;()!()];
.tst.assert_equal["min1 mid-loop NaN converged=0b";r_m1mid_nan`converged;0b];
.tst.assert["min1 mid-loop NaN iterations >= 2";r_m1mid_nan[`iterations]>=2];
r_m1mid_inf:.opt.min1[{$[(x>1.5) and x<2.5;(x-3.5)*x-3.5;0w]};0f;5f;()!()];
.tst.assert_equal["min1 mid-loop Inf converged=0b";r_m1mid_inf`converged;0b];
.tst.assert["min1 mid-loop Inf iterations >= 2";r_m1mid_inf[`iterations]>=2];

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
.tst.assert_throws["min1 string callback";{.opt.min1[{"bad"};0f;1f;()!()]}];
.tst.assert_throws["min1 vector callback";{.opt.min1[{1 2f};0f;1f;()!()]}];
