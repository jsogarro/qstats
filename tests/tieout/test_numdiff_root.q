/ test_numdiff_root.q — Tie-out tests for Wave 3 numerical differentiation,
/ 1D root-finding, and 1D bounded minimisation against statsmodels / scipy.

-1 "\n--- Numdiff & 1D Root/Min Tie-Out Tests ---";

ref:.j.k raze read0 `:tests/reference/numdiff_root.json;

/ Helper: compare two 2D float matrices element-by-element
.tst._assert_mat_approx:{[nm;act;exp;tol]
  ok_shape:(count act)=count exp;
  if[ok_shape; ok_shape:all (count each act)=count each exp];
  .tst.assert[nm," shape";ok_shape];
  if[ok_shape; .tst.assert_approx[nm;`float$raze act;`float$raze exp;tol]];
 };

/ ----- 1. Numerical differentiation (.opt.approx_fprime, grad, approx_hess1/2/3, hess) -----
-1 "\nTesting .opt.{approx_fprime,grad,approx_hess1,approx_hess2,approx_hess3,hess}:";

nd:ref`numdiff;
qp:nd`quad_params;
qA:"f"$qp`A;
qb:"f"$qp`b;
qc:`float$qp`c;
f_quad:{[A;b;c;x] (0.5*sum x*A mmu x)-(sum b*x)-c}[qA;qb;qc;];

f_rosen:{[x] a:1f-x 0; b:x[1]-(x 0)*x 0; (a*a)+100f*b*b};

ld:nd`logit_data;
lX:"f"$ld`X;
ly:"f"$ld`y;
f_logit:{[X;y;beta] eta:X mmu beta; sum (log 1f+exp eta)-y*eta}[lX;ly;];

f_scalar1:{[x] x0:x 0; (x0*x0*x0)-2f*x0};

f_vec:{[x]
  x0:x 0; x1:x 1; x2:x 2;
  ((x0*x0)+x1*x2; ((sin x0)*exp x1)-x2; (x0*x1*x1)+cos x2; x0+(-2f*x1)+3f*x2)
 };

f_vec1:{[x] x0:x 0; (x0*x0; sin x0; exp x0)};

/ Run full scalar-objective numdiff bundle for one reference entry
chk_nd_bundle:{[nm;fn;c]
  xv:`float$c`x;
  .tst.assert_approx[nm," approx_fprime fwd";.opt.approx_fprime[fn;xv;()!()];`float$c`fprime_fwd;1e-9];
  .tst.assert_approx[nm," approx_fprime ctr";.opt.approx_fprime[fn;xv;enlist[`centered]!enlist 1b];`float$c`fprime_ctr;1e-9];
  .tst.assert_approx[nm," grad";.opt.grad[fn;xv];`float$c`fprime_ctr;1e-9];
  .tst._assert_mat_approx[nm," approx_hess1";.opt.approx_hess1[fn;xv;()!()];"f"$c`hess1;1e-9];
  r1:.opt.approx_hess1[fn;xv;enlist[`return_grad]!enlist 1b];
  .tst._assert_mat_approx[nm," approx_hess1 return_grad hess";r1`hess;"f"$c`hess1;1e-9];
  .tst.assert_approx[nm," approx_hess1 return_grad grad";r1`grad;`float$c`hess1_grad;1e-9];
  .tst._assert_mat_approx[nm," approx_hess2";.opt.approx_hess2[fn;xv;()!()];"f"$c`hess2;1e-9];
  r2:.opt.approx_hess2[fn;xv;enlist[`return_grad]!enlist 1b];
  .tst._assert_mat_approx[nm," approx_hess2 return_grad hess";r2`hess;"f"$c`hess2;1e-9];
  .tst.assert_approx[nm," approx_hess2 return_grad grad";r2`grad;`float$c`hess2_grad;1e-9];
  .tst._assert_mat_approx[nm," approx_hess3";.opt.approx_hess3[fn;xv;()!()];"f"$c`hess3;1e-9];
  .tst._assert_mat_approx[nm," hess";.opt.hess[fn;xv];"f"$c`hess3;1e-9];
  if[`eps_custom in key c;
    ec:`float$c`eps_custom;
    .tst.assert_approx[nm," fprime fwd eps";.opt.approx_fprime[fn;xv;enlist[`epsilon]!enlist ec];`float$c`fprime_fwd_eps;1e-9];
    .tst.assert_approx[nm," fprime ctr eps";.opt.approx_fprime[fn;xv;`epsilon`centered!(ec;1b)];`float$c`fprime_ctr_eps;1e-9];
    .tst._assert_mat_approx[nm," hess1 eps";.opt.approx_hess1[fn;xv;enlist[`epsilon]!enlist ec];"f"$c`hess1_eps;1e-9];
    .tst._assert_mat_approx[nm," hess2 eps";.opt.approx_hess2[fn;xv;enlist[`epsilon]!enlist ec];"f"$c`hess2_eps;1e-9];
    .tst._assert_mat_approx[nm," hess3 eps";.opt.approx_hess3[fn;xv;enlist[`epsilon]!enlist ec];"f"$c`hess3_eps;1e-9]];
 };

chk_nd_bundle["quad_pt";f_quad;nd`quad_pt];
chk_nd_bundle["quad_zero";f_quad;nd`quad_zero];
chk_nd_bundle["rosen_off";f_rosen;nd`rosen_off];
chk_nd_bundle["rosen_min";f_rosen;nd`rosen_min];
chk_nd_bundle["logit_pt";f_logit;nd`logit_pt];
chk_nd_bundle["logit_zero";f_logit;nd`logit_zero];
chk_nd_bundle["scalar_1d";f_scalar1;nd`scalar_1d];

/ Vector-valued Jacobians
j43:nd`jacobian_4x3;
jx:`float$j43`x;
.tst._assert_mat_approx["jacobian_4x3 fwd";.opt.approx_fprime[f_vec;jx;()!()];"f"$j43`fwd;1e-9];
.tst._assert_mat_approx["jacobian_4x3 ctr";.opt.approx_fprime[f_vec;jx;enlist[`centered]!enlist 1b];"f"$j43`ctr;1e-9];
.tst._assert_mat_approx["jacobian_4x3 grad";.opt.grad[f_vec;jx];"f"$j43`ctr;1e-9];
.tst._assert_mat_approx["jacobian_4x3 fwd eps";.opt.approx_fprime[f_vec;jx;enlist[`epsilon]!enlist `float$j43`eps];"f"$j43`fwd_eps;1e-9];
.tst._assert_mat_approx["jacobian_4x3 ctr eps";.opt.approx_fprime[f_vec;jx;`epsilon`centered!(`float$j43`eps;1b)];"f"$j43`ctr_eps;1e-9];

j31:nd`jacobian_3x1;
jx1:`float$j31`x;
.tst._assert_mat_approx["jacobian_3x1 fwd";.opt.approx_fprime[f_vec1;jx1;()!()];"f"$j31`fwd;1e-9];
.tst._assert_mat_approx["jacobian_3x1 ctr";.opt.approx_fprime[f_vec1;jx1;enlist[`centered]!enlist 1b];"f"$j31`ctr;1e-9];
.tst._assert_mat_approx["jacobian_3x1 grad";.opt.grad[f_vec1;jx1];"f"$j31`ctr;1e-9];

/ ----- 2. Brent 1D root finding (.opt.brent) -----
-1 "\nTesting .opt.brent:";

brent_fns:(`cubic`trig`exp_shift`reversed_bracket`endpoint_lo`endpoint_hi`near_zero`large_root`steep_exp)!(
  {(x*x*x)-x+2f};
  {(cos x)-x};
  {(exp x)-5f};
  {3f-x*x};
  {x-2f};
  {x-2f};
  {((sin x)+0.5*x)-1e-7};
  {x-12345.6789};
  {(exp 10f*x)-100f}
 );

{[c]
  nm:c`name;
  fn:brent_fns `$nm;
  res:.opt.brent[fn;`float$c`lo;`float$c`hi;()!()];
  .tst.assert["brent(",nm,") keys";all `x`fval`converged`iterations`message in key res];
  .tst.assert_equal["brent(",nm,") converged";res`converged;c`converged];
  .tst.assert_approx["brent(",nm,") x";res`x;`float$c`x;1e-10];
  .tst.assert_approx["brent(",nm,") fval";res`fval;`float$c`fval;1e-10];
 } each ref`brent;

/ ----- 3. Expanding Brent root finding (.opt.brentq_expanding) -----
-1 "\nTesting .opt.brentq_expanding:";

bqe_fns:(`inc_pos`inc_neg`dec_pos`dec_neg`fixed_low_log`fixed_upp_exp`explicit_dec`symmetric_zero`custom_factor`both_bounds)!(
  {x-25.5};
  {x+42.75};
  {18.25-x};
  {-33.5-x};
  {(log x)-3.5};
  {(exp x)-0.001};
  {100f-x*x*x};
  {(x*x)-9f};
  {x-500.25};
  {(x*x*x)-8f}
 );

{[c]
  nm:c`name;
  fn:bqe_fns `$nm;
  o:c`opts;
  opts:$[99h=type o; $[0=count o; ()!(); o]; ()!()];
  r_scalar:.opt.brentq_expanding[fn;opts];
  .tst.assert_approx["brentq_expanding(",nm,") scalar x";r_scalar;`float$c`x;1e-6];
  opts_full:opts,enlist[`full_output]!enlist 1b;
  res:.opt.brentq_expanding[fn;opts_full];
  .tst.assert["brentq_expanding(",nm,") full keys";
    all `x`fval`converged`iterations`message`iterations_expand`start_bounds`brentq_bounds`increasing in key res];
  .tst.assert_equal["brentq_expanding(",nm,") converged";res`converged;c`converged];
  .tst.assert_approx["brentq_expanding(",nm,") x";res`x;`float$c`x;1e-6];
  .tst.assert_approx["brentq_expanding(",nm,") fval";res`fval;`float$c`fval;1e-4];
  .tst.assert_equal["brentq_expanding(",nm,") iterations_expand";`long$res`iterations_expand;`long$c`iterations_expand];
  .tst.assert_approx["brentq_expanding(",nm,") start_bounds";`float$res`start_bounds;`float$c`start_bounds;1e-12];
  .tst.assert_approx["brentq_expanding(",nm,") brentq_bounds";`float$res`brentq_bounds;`float$c`brentq_bounds;1e-12];
 } each ref`brentq_expanding;

/ ----- 4. 1D bounded minimisation (.opt.min1) -----
-1 "\nTesting .opt.min1:";

min1_fns:(`quad_interior`trig_unimodal`skewed_exp`skewed_log`boundary_left`boundary_right`steep_asym`narrow_sym)!(
  {d:x-2.3; 1f+d*d};
  {neg sin x};
  {(exp x)-3f*x};
  {(x*log x)-x};
  {d:x+2f; d*d};
  {d:x-10f; d*d};
  {d:x-1.7; (d*d)+0.1*exp 2f*x};
  {(cos x)+0.5*x*x}
 );

{[c]
  nm:c`name;
  fn:min1_fns `$nm;
  res:.opt.min1[fn;`float$c`lo;`float$c`hi;()!()];
  .tst.assert["min1(",nm,") keys";all `x`fval`converged`iterations`message in key res];
  .tst.assert_equal["min1(",nm,") converged";res`converged;c`converged];
  .tst.assert_approx["min1(",nm,") x";res`x;`float$c`x;1e-6];
  .tst.assert_approx["min1(",nm,") fval";res`fval;`float$c`fval;1e-10];
 } each ref`min1;
