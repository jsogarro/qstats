/ test_opt_core.q — Tie-out tests for Wave 4 core multivariate optimisers
/ (.opt.newton, .opt.bfgs, .opt.lbfgs, .opt.nm, .opt.fit) against statsmodels / scipy.

-1 "\n--- Core Multivariate Optimisers Tie-Out Tests ---";

ref:.j.k raze read0 `:tests/reference/opt_core.json;

/ Helper: check core result contract keys, converged flag, x, and fval
.tst._chk_opt_res:{[nm;res;x_exp;f_exp;xtol;ftol]
  .tst.assert[nm," keys";all `x`fval`converged`iterations`message in key res];
  .tst.assert_equal[nm," converged";res`converged;1b];
  .tst.assert[nm," x type";9h=type res`x];
  .tst.assert_approx[nm," x";res`x;`float$x_exp;xtol];
  .tst.assert_approx[nm," fval";res`fval;`float$f_exp;ftol];
 };

/ Helper: convert JSON bound pair (which may contain (::) or 0n for None) to q bound pair
.tst._json_bnds:{[bs]
  {[p]
    lo:$[(p 0)~(::);-0w;null p 0;-0w;`float$p 0];
    hi:$[(p 1)~(::);0w;null p 1;0w;`float$p 1];
    (lo;hi)
   } each bs
 };

/ Overflow-safe log(1 + exp(eta)) for logistic NLL
.tst._log1pexp:{[eta] {$[x>0f;x+log 1f+exp neg x;log 1f+exp x]} each eta};

/ ----- 1. 2D Rosenbrock -----
-1 "\nTesting Wave 4 optimisers on 2D Rosenbrock:";

rb:ref`rosenbrock;
rb_x0:`float$rb`x0;
rb_xe:`float$rb`x_exact;
rb_fe:`float$rb`fval_exact;
rb_m:rb`methods;

f_rb:{[x] a:1f-x 0; b:x[1]-(x 0)*x 0; (a*a)+100f*b*b};
g_rb:{[x]
  x0:x 0; x1:x 1; b:x1-x0*x0;
  ((-2f*1f-x0)-400f*x0*b; 200f*b)
 };
h_rb:{[x]
  x0:x 0; x1:x 1;
  ((2f-400f*x1-3f*x0*x0; -400f*x0); (-400f*x0; 200f))
 };

r_rb_nw:.opt.newton[f_rb;g_rb;h_rb;rb_x0;`tol`maxiter!(1e-10;200)];
.tst._chk_opt_res["rosen newton analytic";r_rb_nw;rb_m[`newton]`x;rb_m[`newton]`fval;1e-6;1e-8];
.tst.assert_approx["rosen newton analytic vs exact x";r_rb_nw`x;rb_xe;1e-6];

r_rb_nw_fd:.opt.newton[f_rb;(::);(::);rb_x0;`tol`maxiter!(1e-8;200)];
.tst._chk_opt_res["rosen newton numdiff";r_rb_nw_fd;rb_xe;rb_fe;1e-6;1e-8];

r_rb_bf:.opt.bfgs[f_rb;g_rb;rb_x0;`gtol`maxiter!(1e-8;500)];
.tst._chk_opt_res["rosen bfgs analytic";r_rb_bf;rb_m[`bfgs]`x;rb_m[`bfgs]`fval;1e-6;1e-8];
.tst.assert["rosen bfgs extra keys";all `gopt`Hinv in key r_rb_bf];
.tst.assert_approx["rosen bfgs gopt";r_rb_bf`gopt;0 0f;1e-6];

r_rb_bf_fd:.opt.bfgs[f_rb;(::);rb_x0;`gtol`maxiter!(1e-8;500)];
.tst._chk_opt_res["rosen bfgs numdiff";r_rb_bf_fd;rb_xe;rb_fe;1e-6;1e-8];

r_rb_lb:.opt.lbfgs[f_rb;g_rb;rb_x0;`pgtol`factr`maxiter!(1e-8;10f;500)];
.tst._chk_opt_res["rosen lbfgs analytic";r_rb_lb;rb_m[`lbfgs]`x;rb_m[`lbfgs]`fval;1e-6;1e-8];
.tst.assert["rosen lbfgs gopt key";`gopt in key r_rb_lb];

r_rb_lb_fd:.opt.lbfgs[f_rb;(::);rb_x0;`pgtol`factr`maxiter!(1e-8;10f;500)];
.tst._chk_opt_res["rosen lbfgs numdiff";r_rb_lb_fd;rb_xe;rb_fe;1e-6;1e-8];

r_rb_nm:.opt.nm[f_rb;rb_x0;`xtol`ftol`maxiter!(1e-4;1e-4;1000)];
.tst._chk_opt_res["rosen nm default";r_rb_nm;rb_m[`nm_default]`x;rb_m[`nm_default]`fval;1e-5;1e-8];

r_rb_nmt:.opt.nm[f_rb;rb_x0;`xtol`ftol`maxiter!(1e-8;1e-8;4000)];
.tst._chk_opt_res["rosen nm tight";r_rb_nmt;rb_xe;rb_fe;1e-6;1e-8];

/ .opt.fit dispatch on Rosenbrock
.tst._chk_opt_res["rosen fit default(bfgs)";.opt.fit[f_rb;rb_x0;`score`gtol!(g_rb;1e-8)];rb_xe;rb_fe;1e-6;1e-8];
.tst._chk_opt_res["rosen fit newton";.opt.fit[f_rb;rb_x0;`method`score`hess`tol!(`newton;g_rb;h_rb;1e-10)];rb_xe;rb_fe;1e-6;1e-8];
.tst._chk_opt_res["rosen fit lbfgs";.opt.fit[f_rb;rb_x0;`method`score`pgtol`factr!(`lbfgs;g_rb;1e-8;10f)];rb_xe;rb_fe;1e-6;1e-8];
.tst._chk_opt_res["rosen fit nm";.opt.fit[f_rb;rb_x0;`method`xtol`ftol`maxiter!(`nm;1e-8;1e-8;4000)];rb_xe;rb_fe;1e-6;1e-8];

/ ----- 2. 4D Logistic NLL -----
-1 "\nTesting Wave 4 optimisers on 4D Logistic NLL:";

lg:ref`logit_4d;
lgX:"f"$lg`X;
lgy:`float$lg`y;
lg_x0:`float$lg`x0;
lg_p:`float$lg`sm_params;
lg_f:`float$lg`sm_nll;
lg_m:lg`methods;

f_lg:{[X;y;b] eta:X mmu b; sum (.tst._log1pexp eta)-y*eta}[lgX;lgy;];
g_lg:{[X;y;b]
  eta:X mmu b;
  p:{$[x>=0f;1f%1f+exp neg x;[e:exp x;e%1f+e]]} each eta;
  (flip X) mmu p-y
 }[lgX;lgy;];
h_lg:{[X;b]
  eta:X mmu b;
  p:{$[x>=0f;1f%1f+exp neg x;[e:exp x;e%1f+e]]} each eta;
  w:p*1f-p;
  (flip X) mmu X*w
 }[lgX;];

r_lg_nw:.opt.newton[f_lg;g_lg;h_lg;lg_x0;`tol`maxiter!(1e-10;100)];
.tst._chk_opt_res["logit4d newton analytic";r_lg_nw;lg_p;lg_f;1e-6;1e-8];

r_lg_nw_fd:.opt.newton[f_lg;(::);(::);lg_x0;`tol`maxiter!(1e-8;100)];
.tst._chk_opt_res["logit4d newton numdiff";r_lg_nw_fd;lg_p;lg_f;1e-6;1e-8];

r_lg_bf:.opt.bfgs[f_lg;g_lg;lg_x0;`gtol`maxiter!(1e-8;200)];
.tst._chk_opt_res["logit4d bfgs analytic";r_lg_bf;lg_p;lg_f;1e-6;1e-8];
.tst.assert_approx["logit4d bfgs gopt";r_lg_bf`gopt;4#0f;1e-6];
/ Check BFGS inverse Hessian approximates exact H^-1 at optimum
.tst.assert_equal["logit4d bfgs Hinv sym";r_lg_bf`Hinv;flip r_lg_bf`Hinv];
.tst.assert_approx["logit4d bfgs Hinv vs exact";raze r_lg_bf`Hinv;raze "f"$lg`hess_inv_opt;5e-2];

r_lg_bf_fd:.opt.bfgs[f_lg;(::);lg_x0;`gtol`maxiter!(1e-8;200)];
.tst._chk_opt_res["logit4d bfgs numdiff";r_lg_bf_fd;lg_p;lg_f;1e-6;1e-8];

r_lg_lb:.opt.lbfgs[f_lg;g_lg;lg_x0;`pgtol`factr`maxiter!(1e-8;10f;200)];
.tst._chk_opt_res["logit4d lbfgs analytic";r_lg_lb;lg_p;lg_f;1e-6;1e-8];

r_lg_lb_fd:.opt.lbfgs[f_lg;(::);lg_x0;`pgtol`factr`maxiter!(1e-8;10f;200)];
.tst._chk_opt_res["logit4d lbfgs numdiff";r_lg_lb_fd;lg_p;lg_f;1e-6;1e-8];

r_lg_nm:.opt.nm[f_lg;lg_x0;`xtol`ftol`maxiter!(1e-4;1e-4;1500)];
.tst._chk_opt_res["logit4d nm default";r_lg_nm;lg_m[`nm_default]`x;lg_m[`nm_default]`fval;1e-5;1e-8];

r_lg_nmt:.opt.nm[f_lg;lg_x0;`xtol`ftol`maxiter!(1e-8;1e-8;6000)];
.tst._chk_opt_res["logit4d nm tight";r_lg_nmt;lg_p;lg_f;1e-6;1e-8];

/ ----- 3. 5D Poisson NLL -----
-1 "\nTesting Wave 4 optimisers on 5D Poisson NLL:";

po:ref`poisson_5d;
poX:"f"$po`X;
poy:`float$po`y;
po_x0:`float$po`x0;
po_p:`float$po`sm_params;
po_f:`float$po`sm_nll;
po_m:po`methods;
po_c:sum .special.lgamma poy+1f;

f_po:{[X;y;c;b] eta:X mmu b; (sum (exp eta)-y*eta)+c}[poX;poy;po_c;];
g_po:{[X;y;b] eta:X mmu b; (flip X) mmu (exp eta)-y}[poX;poy;];
h_po:{[X;b] eta:X mmu b; (flip X) mmu X*exp eta}[poX;];

r_po_nw:.opt.newton[f_po;g_po;h_po;po_x0;`tol`maxiter!(1e-10;100)];
.tst._chk_opt_res["poisson5d newton analytic";r_po_nw;po_p;po_f;1e-6;1e-8];

r_po_bf:.opt.bfgs[f_po;g_po;po_x0;`gtol`maxiter!(1e-8;200)];
.tst._chk_opt_res["poisson5d bfgs analytic";r_po_bf;po_p;po_f;1e-6;1e-8];

r_po_bf_fd:.opt.bfgs[f_po;(::);po_x0;`gtol`maxiter!(1e-8;200)];
.tst._chk_opt_res["poisson5d bfgs numdiff";r_po_bf_fd;po_p;po_f;1e-6;1e-8];

r_po_lb:.opt.lbfgs[f_po;g_po;po_x0;`pgtol`factr`maxiter!(1e-8;10f;200)];
.tst._chk_opt_res["poisson5d lbfgs analytic";r_po_lb;po_p;po_f;1e-6;1e-8];

r_po_nm:.opt.nm[f_po;po_x0;`xtol`ftol`maxiter!(1e-4;1e-4;2000)];
.tst._chk_opt_res["poisson5d nm default";r_po_nm;po_m[`nm_default]`x;po_m[`nm_default]`fval;1e-5;1e-8];

r_po_nmt:.opt.nm[f_po;po_x0;`xtol`ftol`maxiter!(1e-8;1e-8;8000)];
.tst._chk_opt_res["poisson5d nm tight";r_po_nmt;po_p;po_f;1e-6;1e-8];

/ ----- 4. 10D ill-conditioned quadratic -----
-1 "\nTesting Wave 4 optimisers on 10D ill-conditioned quadratic:";

q10:ref`quad_10d;
q10A:"f"$q10`A;
q10b:`float$q10`b;
q10c:`float$q10`c;
q10_x0:`float$q10`x0;
q10_xe:`float$q10`x_exact;
q10_fe:`float$q10`fval_exact;

f_q10:{[A;b;c;x] ((0.5*sum x*A mmu x)-sum b*x)+c}[q10A;q10b;q10c;];
g_q10:{[A;b;x] (A mmu x)-b}[q10A;q10b;];
h_q10:{[A;x] A}[q10A;];

/ statsmodels regularises the Hessian in place. All methods must minimise the same quadratic.
{[m]
  r:q10[`methods]m;
  .tst.assert_approx["quad10d reference fval ",string m;f_q10[`float$r`x];r`fval;1e-12];
 } each `newton`bfgs`lbfgs;

r_q10_nw:.opt.newton[f_q10;g_q10;h_q10;q10_x0;`tol`maxiter!(1e-10;100)];
.tst._chk_opt_res["quad10d newton";r_q10_nw;q10_xe;q10_fe;1e-6;1e-8];

r_q10_bf:.opt.bfgs[f_q10;g_q10;q10_x0;`gtol`maxiter!(1e-8;500)];
.tst._chk_opt_res["quad10d bfgs";r_q10_bf;q10_xe;q10_fe;1e-6;1e-8];

r_q10_lb:.opt.lbfgs[f_q10;g_q10;q10_x0;`pgtol`factr`m`maxiter!(1e-8;10f;10;500)];
.tst._chk_opt_res["quad10d lbfgs";r_q10_lb;q10_xe;q10_fe;1e-6;1e-8];

.tst._chk_opt_res["quad10d fit lbfgs";.opt.fit[f_q10;q10_x0;`method`score`pgtol`factr`maxiter!(`lbfgs;g_q10;1e-8;10f;500)];q10_xe;q10_fe;1e-6;1e-8];

/ ----- 5. 3D box-constrained quadratic (.opt.lbfgs bounds) -----
-1 "\nTesting .opt.lbfgs on 3D box-constrained quadratic:";

bq:ref`box_quad_3d;
bqA:"f"$bq`A;
bqb:`float$bq`b;
bqc:`float$bq`c;
f_bq:{[A;b;c;x] ((0.5*sum x*A mmu x)-sum b*x)+c}[bqA;bqb;bqc;];
g_bq:{[A;b;x] (A mmu x)-b}[bqA;bqb;];

{[c]
  nm:c`name;
  x0:`float$c`x0;
  bnds:.tst._json_bnds c`bounds;
  res:.opt.lbfgs[f_bq;g_bq;x0;`bounds`pgtol`factr`maxiter!(bnds;1e-10;0f;200)];
  .tst._chk_opt_res["box3 lbfgs analytic(",nm,")";res;c`x;c`fval;1e-6;1e-8];
  .tst.assert_approx["box3 lbfgs gopt(",nm,")";res`gopt;`float$c`gopt;1e-5];
  res_fd:.opt.lbfgs[f_bq;(::);x0;`bounds`pgtol`factr`maxiter!(bnds;1e-8;0f;200)];
  .tst._chk_opt_res["box3 lbfgs numdiff(",nm,")";res_fd;c`x;c`fval;1e-6;1e-8];
  res_fit:.opt.fit[f_bq;x0;`method`score`bounds`pgtol`factr`maxiter!(`lbfgs;g_bq;bnds;1e-10;0f;200)];
  .tst._chk_opt_res["box3 fit lbfgs(",nm,")";res_fit;c`x;c`fval;1e-6;1e-8];
 } each bq`cases;

/ Broadcast single-pair bounds (0f; 0w) matches broadcast_nonneg case
bnn:first (bq`cases) where {x~"broadcast_nonneg"} each (bq`cases)[;`name];
r_bcast:.opt.lbfgs[f_bq;g_bq;`float$bnn`x0;`bounds`pgtol`factr`maxiter!((0f;0w);1e-10;0f;200)];
.tst._chk_opt_res["box3 lbfgs broadcast (0f;0w)";r_bcast;bnn`x;bnn`fval;1e-6;1e-8];
