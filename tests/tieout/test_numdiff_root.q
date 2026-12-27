/ test_numdiff_root.q — Tie-out tests for Wave 3 numerical differentiation,
/ 1D root-finding, and 1D bounded minimisation against statsmodels / scipy.

-1 "\n--- Numdiff & 1D Root/Min Tie-Out Tests ---";

ref:.j.k raze read0 `:tests/reference/numdiff_root.json;

/ Helper: compare two 2D float matrices element-by-element
.tst._assert_mat_approx:{[nm;act;expt;tol]
  ok_shape:(0h=type act) and ((count act)=count expt) and all {9h=type x} each act;
  if[ok_shape; ok_shape:all (count each act)=count each expt];
  .tst.assert[nm," shape";ok_shape];
  if[ok_shape; .tst.assert_approx[nm;`float$raze act;`float$raze expt;tol]];
 };

/ ----- 1. Numerical differentiation (.opt.approx_fprime, grad, approx_hess1/2/3, hess) -----
-1 "\nTesting .opt.{approx_fprime,grad,approx_hess1,approx_hess2,approx_hess3,hess}:";

nd:ref`numdiff;
qp:nd`quad_params;
qA:"f"$qp`A;
qb:"f"$qp`b;
qc:`float$qp`c;
f_quad:{[A;b;c;x] ((0.5*sum x*A mmu x)-sum b*x)+c}[qA;qb;qc;];

f_rosen:{[x] a:1f-x 0; b:x[1]-(x 0)*x 0; (a*a)+100f*b*b};

ld:nd`logit_data;
lX:"f"$ld`X;
ly:"f"$ld`y;
f_logit:{[X;y;beta] eta:X mmu beta; sum (log 1f+exp eta)-y*eta}[lX;ly;];

f_scalar1:{[x] x0:x 0; (x0 xexp 3f)-2f*x0};
f_scalar1_sc:{[x] (x xexp 3f)-2f*x};

f_vec:{[x]
  x0:x 0; x1:x 1; x2:x 2;
  ((x0*x0)+x1*x2; ((sin x0)*exp x1)-x2; (x0*x1*x1)+cos x2; x0+(-2f*x1)+3f*x2)
 };

f_vec_poly:{[x]
  x0:x 0; x1:x 1; x2:x 2;
  ((x0*x0)+x1*x2; (x0*x1)-2f*x2*x2; (x0*x1*x1)+x2 xexp 3f; x0+(-2f*x1)+3f*x2)
 };

f_vec_2x4:{[x]
  x0:x 0; x1:x 1; x2:x 2; x3:x 3;
  (((x0*x0)+(2f*x1)*x2)-x3; ((x0*x3)-x1*x1)+(3f*x2)*x3)
 };

f_vec1:{[x] x0:x 0; (x0*x0; sin x0; exp x0)};

/ Run full scalar-objective numdiff bundle for one reference entry.
/ tols: (fprime_fwd; fprime_ctr; hess12; hess12_grad; hess3; custom_eps; custom_hess12_eps)
chk_nd_bundle:{[nm;fn;c;tols]
  xv:`float$c`x;
  t_ff:tols 0; t_fc:tols 1; t_h12:tols 2; t_hg:tols 3; t_h3:tols 4; t_ce:tols 5; t_che:tols 6;
  .tst.assert_approx[nm," approx_fprime fwd";.opt.approx_fprime[fn;xv;()!()];`float$c`fprime_fwd;t_ff];
  .tst.assert_approx[nm," approx_fprime ctr";.opt.approx_fprime[fn;xv;enlist[`centered]!enlist 1b];`float$c`fprime_ctr;t_fc];
  .tst.assert_approx[nm," grad";.opt.grad[fn;xv];`float$c`fprime_ctr;t_fc];
  .tst._assert_mat_approx[nm," approx_hess1";.opt.approx_hess1[fn;xv;()!()];"f"$c`hess1;t_h12];
  r1:.opt.approx_hess1[fn;xv;enlist[`return_grad]!enlist 1b];
  .tst._assert_mat_approx[nm," approx_hess1 return_grad hess";r1`hess;"f"$c`hess1;t_h12];
  .tst.assert_approx[nm," approx_hess1 return_grad grad";r1`grad;`float$c`hess1_grad;t_hg];
  .tst._assert_mat_approx[nm," approx_hess2";.opt.approx_hess2[fn;xv;()!()];"f"$c`hess2;t_h12];
  r2:.opt.approx_hess2[fn;xv;enlist[`return_grad]!enlist 1b];
  .tst._assert_mat_approx[nm," approx_hess2 return_grad hess";r2`hess;"f"$c`hess2;t_h12];
  .tst.assert_approx[nm," approx_hess2 return_grad grad";r2`grad;`float$c`hess2_grad;t_hg];
  .tst._assert_mat_approx[nm," approx_hess3";.opt.approx_hess3[fn;xv;()!()];"f"$c`hess3;t_h3];
  .tst._assert_mat_approx[nm," hess";.opt.hess[fn;xv];"f"$c`hess3;t_h3];
  if[`eps_custom in key c;
    ec:`float$c`eps_custom;
    .tst.assert_approx[nm," fprime fwd eps";.opt.approx_fprime[fn;xv;enlist[`epsilon]!enlist ec];`float$c`fprime_fwd_eps;t_ce];
    .tst.assert_approx[nm," fprime ctr eps";.opt.approx_fprime[fn;xv;`epsilon`centered!(ec;1b)];`float$c`fprime_ctr_eps;t_ce];
    .tst._assert_mat_approx[nm," hess1 eps";.opt.approx_hess1[fn;xv;enlist[`epsilon]!enlist ec];"f"$c`hess1_eps;t_che];
    .tst._assert_mat_approx[nm," hess2 eps";.opt.approx_hess2[fn;xv;enlist[`epsilon]!enlist ec];"f"$c`hess2_eps;t_che];
    .tst._assert_mat_approx[nm," hess3 eps";.opt.approx_hess3[fn;xv;enlist[`epsilon]!enlist ec];"f"$c`hess3_eps;t_ce]];
  if[`grad_exact in key c;
    .tst.assert_approx[nm," grad vs exact";.opt.grad[fn;xv];`float$c`grad_exact;1e-8];
    .tst._assert_mat_approx[nm," hess vs exact";.opt.hess[fn;xv];"f"$c`hess_exact;1e-5]];
 };

/ Algebraic objectives match statsmodels to 1e-9 across every stencil and epsilon.
tol_exact:7#1e-9;
/ Transcendental logit NLL: 1-3 ULP libm and sum-order diffs amplify by 1/h and 1/h^2
/ (reference itself differs from 80-digit exact FD by 6.89e-6 on logit_pt hess3,
/ 1.03e-2 on logit_zero hess1/2, and 7.66e-9/7.13e-9 on logit_large hess1/2_eps).
tol_logit_pt:(2e-6;1e-8;1e-2;5e-9;1e-5;1e-8;1e-8);
tol_logit_zero:(3e-6;1e-8;2e-2;5e-9;1e-5;1e-8;1e-8);
tol_logit_large:(1e-7;1e-9;1e-4;1e-9;1e-7;5e-9;1e-8);

chk_nd_bundle["quad_pt";f_quad;nd`quad_pt;tol_exact];
chk_nd_bundle["quad_zero";f_quad;nd`quad_zero;tol_exact];
chk_nd_bundle["quad_small_x";f_quad;nd`quad_small_x;tol_exact];
chk_nd_bundle["rosen_off";f_rosen;nd`rosen_off;tol_exact];
chk_nd_bundle["rosen_min";f_rosen;nd`rosen_min;tol_exact];
chk_nd_bundle["logit_pt";f_logit;nd`logit_pt;tol_logit_pt];
chk_nd_bundle["logit_zero";f_logit;nd`logit_zero;tol_logit_zero];
chk_nd_bundle["logit_large";f_logit;nd`logit_large;tol_logit_large];
chk_nd_bundle["scalar_1d";f_scalar1;nd`scalar_1d;tol_exact];

/ True scalar x (type -9h) against scalar_1d reference
s1:nd`scalar_1d;
xs:first `float$s1`x;
s1_ec:`float$s1`eps_custom;
s1_ff:.opt.approx_fprime[f_scalar1_sc;xs;()!()];
s1_fc:.opt.approx_fprime[f_scalar1_sc;xs;enlist[`centered]!enlist 1b];
s1_g:.opt.grad[f_scalar1_sc;xs];
s1_ffe:.opt.approx_fprime[f_scalar1_sc;xs;enlist[`epsilon]!enlist s1_ec];
s1_fce:.opt.approx_fprime[f_scalar1_sc;xs;`epsilon`centered!(s1_ec;1b)];
.tst.assert["scalar_1d_sc fprime fwd scalar type";-9h=type s1_ff];
.tst.assert_approx["scalar_1d_sc fprime fwd";s1_ff;first `float$s1`fprime_fwd;1e-9];
.tst.assert["scalar_1d_sc fprime ctr scalar type";-9h=type s1_fc];
.tst.assert_approx["scalar_1d_sc fprime ctr";s1_fc;first `float$s1`fprime_ctr;1e-9];
.tst.assert["scalar_1d_sc grad scalar type";-9h=type s1_g];
.tst.assert_approx["scalar_1d_sc grad";s1_g;first `float$s1`fprime_ctr;1e-9];
.tst.assert_approx["scalar_1d_sc fprime fwd eps";s1_ffe;first `float$s1`fprime_fwd_eps;1e-9];
.tst.assert_approx["scalar_1d_sc fprime ctr eps";s1_fce;first `float$s1`fprime_ctr_eps;1e-9];
.tst._assert_mat_approx["scalar_1d_sc approx_hess1";.opt.approx_hess1[f_scalar1_sc;xs;()!()];"f"$s1`hess1;1e-9];
s1_r1:.opt.approx_hess1[f_scalar1_sc;xs;enlist[`return_grad]!enlist 1b];
.tst._assert_mat_approx["scalar_1d_sc approx_hess1 return_grad hess";s1_r1`hess;"f"$s1`hess1;1e-9];
.tst.assert["scalar_1d_sc approx_hess1 return_grad scalar type";-9h=type s1_r1`grad];
.tst.assert_approx["scalar_1d_sc approx_hess1 return_grad grad";s1_r1`grad;first `float$s1`hess1_grad;1e-9];
.tst._assert_mat_approx["scalar_1d_sc approx_hess2";.opt.approx_hess2[f_scalar1_sc;xs;()!()];"f"$s1`hess2;1e-9];
s1_r2:.opt.approx_hess2[f_scalar1_sc;xs;enlist[`return_grad]!enlist 1b];
.tst._assert_mat_approx["scalar_1d_sc approx_hess2 return_grad hess";s1_r2`hess;"f"$s1`hess2;1e-9];
.tst.assert["scalar_1d_sc approx_hess2 return_grad scalar type";-9h=type s1_r2`grad];
.tst.assert_approx["scalar_1d_sc approx_hess2 return_grad grad";s1_r2`grad;first `float$s1`hess2_grad;1e-9];
.tst._assert_mat_approx["scalar_1d_sc approx_hess3";.opt.approx_hess3[f_scalar1_sc;xs;()!()];"f"$s1`hess3;1e-9];
.tst._assert_mat_approx["scalar_1d_sc hess";.opt.hess[f_scalar1_sc;xs];"f"$s1`hess3;1e-9];
.tst._assert_mat_approx["scalar_1d_sc hess1 eps";.opt.approx_hess1[f_scalar1_sc;xs;enlist[`epsilon]!enlist s1_ec];"f"$s1`hess1_eps;1e-9];
.tst._assert_mat_approx["scalar_1d_sc hess2 eps";.opt.approx_hess2[f_scalar1_sc;xs;enlist[`epsilon]!enlist s1_ec];"f"$s1`hess2_eps;1e-9];
.tst._assert_mat_approx["scalar_1d_sc hess3 eps";.opt.approx_hess3[f_scalar1_sc;xs;enlist[`epsilon]!enlist s1_ec];"f"$s1`hess3_eps;1e-9];

/ Vector-valued Jacobians (polynomial exact to 1e-9; transcendental fwd reflects 1-ULP libm / h)
jp:nd`jacobian_poly;
jpx:`float$jp`x;
.tst._assert_mat_approx["jacobian_poly fwd";.opt.approx_fprime[f_vec_poly;jpx;()!()];"f"$jp`fwd;1e-9];
.tst._assert_mat_approx["jacobian_poly ctr";.opt.approx_fprime[f_vec_poly;jpx;enlist[`centered]!enlist 1b];"f"$jp`ctr;1e-9];
.tst._assert_mat_approx["jacobian_poly grad";.opt.grad[f_vec_poly;jpx];"f"$jp`ctr;1e-9];

j43:nd`jacobian_4x3;
jx:`float$j43`x;
.tst._assert_mat_approx["jacobian_4x3 fwd";.opt.approx_fprime[f_vec;jx;()!()];"f"$j43`fwd;5e-8];
.tst._assert_mat_approx["jacobian_4x3 ctr";.opt.approx_fprime[f_vec;jx;enlist[`centered]!enlist 1b];"f"$j43`ctr;1e-9];
.tst._assert_mat_approx["jacobian_4x3 grad";.opt.grad[f_vec;jx];"f"$j43`ctr;1e-9];
.tst._assert_mat_approx["jacobian_4x3 fwd eps";.opt.approx_fprime[f_vec;jx;enlist[`epsilon]!enlist `float$j43`eps];"f"$j43`fwd_eps;1e-9];
.tst._assert_mat_approx["jacobian_4x3 ctr eps";.opt.approx_fprime[f_vec;jx;`epsilon`centered!(`float$j43`eps;1b)];"f"$j43`ctr_eps;1e-9];

j24:nd`jacobian_2x4;
jx4:`float$j24`x;
.tst._assert_mat_approx["jacobian_2x4 fwd";.opt.approx_fprime[f_vec_2x4;jx4;()!()];"f"$j24`fwd;1e-9];
.tst._assert_mat_approx["jacobian_2x4 ctr";.opt.approx_fprime[f_vec_2x4;jx4;enlist[`centered]!enlist 1b];"f"$j24`ctr;1e-9];
.tst._assert_mat_approx["jacobian_2x4 grad";.opt.grad[f_vec_2x4;jx4];"f"$j24`ctr;1e-9];
.tst._assert_mat_approx["jacobian_2x4 fwd eps";.opt.approx_fprime[f_vec_2x4;jx4;enlist[`epsilon]!enlist `float$j24`eps];"f"$j24`fwd_eps;1e-9];
.tst._assert_mat_approx["jacobian_2x4 ctr eps";.opt.approx_fprime[f_vec_2x4;jx4;`epsilon`centered!(`float$j24`eps;1b)];"f"$j24`ctr_eps;1e-9];

j31:nd`jacobian_3x1;
jx1:`float$j31`x;
.tst._assert_mat_approx["jacobian_3x1 fwd";.opt.approx_fprime[f_vec1;jx1;()!()];"f"$j31`fwd;5e-8];
.tst._assert_mat_approx["jacobian_3x1 ctr";.opt.approx_fprime[f_vec1;jx1;enlist[`centered]!enlist 1b];"f"$j31`ctr;1e-9];
.tst._assert_mat_approx["jacobian_3x1 grad";.opt.grad[f_vec1;jx1];"f"$j31`ctr;1e-9];
.tst._assert_mat_approx["jacobian_3x1 fwd eps";.opt.approx_fprime[f_vec1;jx1;enlist[`epsilon]!enlist `float$j31`eps];"f"$j31`fwd_eps;1e-9];
.tst._assert_mat_approx["jacobian_3x1 ctr eps";.opt.approx_fprime[f_vec1;jx1;`epsilon`centered!(`float$j31`eps;1b)];"f"$j31`ctr_eps;1e-9];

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
  .tst.assert_equal["brentq_expanding(",nm,") full keys";
    key res;`x`fval`converged`iterations`message`iterations_expand`start_bounds`brentq_bounds`increasing];
  .tst.assert_equal["brentq_expanding(",nm,") converged";res`converged;c`converged];
  .tst.assert_approx["brentq_expanding(",nm,") x";res`x;`float$c`x;1e-6];
  .tst.assert_approx["brentq_expanding(",nm,") fval";res`fval;`float$c`fval;1e-10];
  .tst.assert_equal["brentq_expanding(",nm,") iterations_expand";`long$res`iterations_expand;`long$c`iterations_expand];
  .tst.assert_approx["brentq_expanding(",nm,") start_bounds";`float$res`start_bounds;`float$c`start_bounds;1e-12];
  .tst.assert_approx["brentq_expanding(",nm,") brentq_bounds";`float$res`brentq_bounds;`float$c`brentq_bounds;1e-12];
  inc_exp:$[-1h=type c`increasing;c`increasing;0N];
  .tst.assert_equal["brentq_expanding(",nm,") increasing";res`increasing;inc_exp];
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
