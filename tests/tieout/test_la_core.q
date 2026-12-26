/ test_la_core.q — Tie-out tests for Wave 1: .la core & .special erf/erfc substrate
/ Compare against scipy / numpy / statsmodels reference values in tests/reference/la_core.json

-1 "\n--- Wave 1: LA Core & Special erf/erfc Tie-Out Tests ---";

ref_la:.j.k raze read0 `:tests/reference/la_core.json;

/ Helper: shape and NaN/Inf-safe max abs/rel error of matrix/vector
.tst._shape:{[x]
  t:type x;
  $[(0>t) and (abs t) within 5 9h; `long$();
    t in 5 6 7 8 9h; enlist count x;
    0h=t; $[0=count x; enlist 0;
            (0<count first x) and all (.la._is_num_vec each x) and (count first x)=count each x;
              (count x;count first x);
            enlist -1];
    enlist -2]
 };
.tst._max_err:{[a;b]
  sa:.tst._shape a; sb:.tst._shape b;
  if[(not sa~sb) or $[0=count sa;0b;0>first sa]; :0w];
  if[(.la._has_int_inf a) or .la._has_int_inf b; :0w];
  ea:"f"$raze a; eb:"f"$raze b;
  if[(any null ea) or any null eb; :0n];
  if[(any 0w=abs ea) or any 0w=abs eb; :0w];
  $[0=count ea; 0f; max abs ea-eb]
 };
.tst._max_rel:{[a;b]
  e:.tst._max_err[a;b];
  if[(null e) or 0w=e; :e];
  eb:"f"$raze b;
  mx:$[0=count eb; 0f; max abs eb];
  $[0f=mx; $[0f=e; 0f; 0w]; e%mx]
 };
.tst._max_comp_rel:{[a;b]
  e:.tst._max_err[a;b];
  if[(null e) or 0w=e; :e];
  ea:"f"$raze a; eb:"f"$raze b;
  $[0=count eb; 0f; max (abs ea-eb)%1f|abs eb]
 };
.tst._is_triu:{[R]
  m:count R; n:count first R;
  all raze {[R;n;i] k:i&n; $[k=0; enlist 1b; 0f=k#R i]}[R;n;] each til m
 };

/=============================================================================
/ 1. Special erf / erfc / erfinv / erfcinv + pnorm / qnorm refinement
/=============================================================================
-1 "\nTesting .special.erf / .special.erfc / .dist.pnorm (33-pt grid on [-8, 8]):";
serf:ref_la`special_erf;
g33:serf`grid_33;
gx:g33`x;
gerf:.special.erf gx;
gerfc:.special.erfc gx;
gpnorm:.dist.pnorm[gx;0f;1f];
.tst.assert_approx["erf 33-pt grid max_abs_err";.tst._max_err[gerf;g33`erf];0f;1e-12];
.tst.assert_approx["erfc 33-pt grid max_abs_err";.tst._max_err[gerfc;g33`erfc];0f;1e-12];
pos_i:where gx>=0f;
erfc_pos_e:(g33`erfc) pos_i;
.tst.assert_approx["erfc 33-pt grid (x>=0) rel_err";(abs gerfc[pos_i]-erfc_pos_e)%erfc_pos_e;(count pos_i)#0f;1e-12];
.tst.assert_approx["pnorm 33-pt grid max_abs_err";.tst._max_err[gpnorm;g33`pnorm];0f;1e-14];

/ Regression P1: z = 1.4757
p1:serf`pnorm_z14757;
p1_cdf:.dist.pnorm[p1`z;0f;1f];
.tst.assert_approx["pnorm(1.4757) P1 regression";p1_cdf;p1`cdf;1e-12];
.tst.assert_approx["pnorm(1.4757) two-sided P1 regression";2f*1f-p1_cdf;p1`two_sided;1e-12];

/ Cody piecewise seams & deep tails
sm_d:serf`seams;
sx:sm_d`x;
serf_act:.special.erf sx;
serfc_act:.special.erfc sx;
.tst.assert_approx["erf seams max_abs_err";.tst._max_err[serf_act;sm_d`erf];0f;1e-12];
{[x;a;e]
  rel:$[null a;0n;(abs a-e)%e];
  .tst.assert_approx["erfc seam(x=",string[x],") rel_err";rel;0f;1e-11]
 }'[sx;serfc_act;sm_d`erfc];

/ erfinv & erfcinv
-1 "\nTesting .special.erfinv / .special.erfcinv / .dist.qnorm:";
eiv:serf`erfinv;
eiv_act:.special.erfinv eiv`y;
{[y;a;e]
  sc:1f|abs e;
  .tst.assert_approx["erfinv(y=",string[y],") rel_err";(abs a-e)%sc;0f;1e-12]
 }'[eiv`y;eiv_act;eiv`x];

eciv:serf`erfcinv;
eciv_act:.special.erfcinv eciv`y;
{[y;a;e]
  sc:1f|abs e;
  .tst.assert_approx["erfcinv(y=",string[y],") rel_err";(abs a-e)%sc;0f;1e-12]
 }'[eciv`y;eciv_act;eciv`x];

/ Refined .dist.qnorm (fixes 1.6e-9 error at p=0.025; true relative error near median)
qr_d:serf`qnorm_refined;
qr_act:.dist.qnorm[qr_d`p;0f;1f];
{[p;a;e]
  err:$[0f=e; abs a; (abs a-e)%abs e];
  .tst.assert_approx["qnorm_refined(p=",string[p],") rel_err";err;0f;1e-12]
 }'[qr_d`p;qr_act;qr_d`z];

/=============================================================================
/ 2. .la.qr and .la.qr_full
/=============================================================================
-1 "\nTesting .la.qr and .la.qr_full:";
{[c]
  nm:c`name; A:c`A; m:`long$c`m; n:`long$c`n; k:m&n;
  tol:$[nm~"longley_16x7"; 1e-9; 1e-12];
  res:.la.qr A;
  Q:res`q; R:res`r;
  .tst.assert_equal["qr(",nm,") keys";asc key res;`q`r];
  .tst.assert["qr(",nm,") shape";(m=count Q) and (k=count first Q) and (k=count R) and n=count first R];
  .tst.assert["qr(",nm,") R upper-triangular";.tst._is_triu R];
  .tst.assert_approx["qr(",nm,") Q'Q=I";.tst._max_err[(flip Q) mmu Q;.la.eye k];0f;1e-12];
  .tst.assert_approx["qr(",nm,") QR=A";.tst._max_rel[Q mmu R;A];0f;tol];
  resf:.la.qr_full A;
  Qf:resf`q; Rf:resf`r;
  .tst.assert_equal["qr_full(",nm,") keys";asc key resf;`q`r];
  .tst.assert["qr_full(",nm,") shape";(m=count Qf) and (m=count first Qf) and (m=count Rf) and n=count first Rf];
  .tst.assert["qr_full(",nm,") R upper-trapezoidal";.tst._is_triu Rf];
  .tst.assert_approx["qr_full(",nm,") Q'Q=I";.tst._max_err[(flip Qf) mmu Qf;.la.eye m];0f;1e-12];
  .tst.assert_approx["qr_full(",nm,") QR=A";.tst._max_rel[Qf mmu Rf;A];0f;tol];
 } each ref_la`qr_cases;

/ Longley QR solve against numpy lstsq
long_c:first (ref_la`lstsq_cases) where "longley_16x7"~/:(ref_la`lstsq_cases)`name;
lqr:.la.qr long_c`A;
lbeta:.la.solve_tri[lqr`r;(flip lqr`q) mmu long_c`b];
.tst.assert_approx["qr+solve_tri Longley max_comp_rel_err";.tst._max_comp_rel[lbeta;long_c`x];0f;1e-8];

/=============================================================================
/ 3. .la.solve_tri and .la.solve_tri_lower
/=============================================================================
-1 "\nTesting .la.solve_tri and .la.solve_tri_lower:";
st_c:ref_la`solve_tri_cases;
.tst.assert_approx["solve_tri 5x5 vec";.tst._max_err[.la.solve_tri[(st_c`upper_5x5_vec)`R;(st_c`upper_5x5_vec)`b];(st_c`upper_5x5_vec)`x];0f;1e-12];
.tst.assert_approx["solve_tri 5x5 mat";.tst._max_err[.la.solve_tri[(st_c`upper_5x5_mat)`R;(st_c`upper_5x5_mat)`B];(st_c`upper_5x5_mat)`X];0f;1e-12];
.tst.assert_approx["solve_tri_lower 5x5 vec";.tst._max_err[.la.solve_tri_lower[(st_c`lower_5x5_vec)`L;(st_c`lower_5x5_vec)`b];(st_c`lower_5x5_vec)`x];0f;1e-12];
.tst.assert_approx["solve_tri_lower 5x5 mat";.tst._max_err[.la.solve_tri_lower[(st_c`lower_5x5_mat)`L;(st_c`lower_5x5_mat)`B];(st_c`lower_5x5_mat)`X];0f;1e-12];
.tst.assert_approx["solve_tri_lower hilbert6";.tst._max_rel[.la.solve_tri_lower[(st_c`hilbert6_lower)`L;(st_c`hilbert6_lower)`b];(st_c`hilbert6_lower)`x];0f;1e-10];
.tst.assert_approx["solve_tri hilbert6";.tst._max_rel[.la.solve_tri[(st_c`hilbert6_upper)`R;(st_c`hilbert6_upper)`b];(st_c`hilbert6_upper)`x];0f;1e-10];

/=============================================================================
/ 4. .la.chol, .la.logdet, .la.eigh (+ eigen_jacobi/det/cond regressions)
/=============================================================================
-1 "\nTesting .la.chol, .la.logdet, .la.eigh on SPD and symmetric matrices:";
{[c]
  nm:c`name; A:c`A; n:count A;
  L:.la.chol A;
  .tst.assert_approx["chol(",nm,") vs numpy";.tst._max_err[L;c`chol];0f;1e-10];
  .tst.assert_approx["chol(",nm,") L L'=A";.tst._max_rel[L mmu flip L;A];0f;1e-12];
  .tst.assert_approx["logdet(",nm,")";.la.logdet A;c`logdet;1e-10];
  eh:.la.eigh A;
  vals:eh`values; vecs:eh`vectors;
  .tst.assert_equal["eigh(",nm,") keys";asc key eh;`values`vectors];
  .tst.assert["eigh(",nm,") ascending & finite";(not any (null vals) or 0w=abs vals) and all 0f<=1_deltas vals];
  .tst.assert_approx["eigh(",nm,") values";.tst._max_err[vals;c`eigh_values];0f;1e-10];
  .tst.assert_approx["eigh(",nm,") V'V=I";.tst._max_err[(flip vecs) mmu vecs;.la.eye n];0f;1e-10];
  .tst.assert_approx["eigh(",nm,") V D V'=A";.tst._max_rel[(vecs mmu .la.diag_matrix vals) mmu flip vecs;A];0f;1e-10];
  / Pre-parity defect regressions (F1, F2, F3)
  .tst.assert_approx["eigen_jacobi(",nm,") regression";.tst._max_err[.la.eigen_jacobi A;c`eigh_values];0f;1e-10];
  det_ref:`float$c`det;
  .tst.assert_approx["det(",nm,") regression rel_err";(abs (.la.det A)-det_ref)%1f|abs det_ref;0f;1e-10];
  cond_ref:`float$c`cond;
  .tst.assert_approx["cond(",nm,") regression rel_err";(abs (.la.cond A)-cond_ref)%1f|abs cond_ref;0f;1e-6];
 } each ref_la`spd_cases;

{[c]
  nm:c`name; A:c`A; n:count A;
  eh:.la.eigh A;
  vals:eh`values; vecs:eh`vectors;
  .tst.assert["eigh(",nm,") ascending & finite";(not any (null vals) or 0w=abs vals) and all 0f<=1_deltas vals];
  .tst.assert_approx["eigh(",nm,") values";.tst._max_err[vals;c`values];0f;1e-10];
  .tst.assert_approx["eigh(",nm,") V'V=I";.tst._max_err[(flip vecs) mmu vecs;.la.eye n];0f;1e-10];
  .tst.assert_approx["eigh(",nm,") V D V'=A";.tst._max_rel[(vecs mmu .la.diag_matrix vals) mmu flip vecs;A];0f;1e-10];
 } each ref_la`eigh_extra;

/=============================================================================
/ 5. .la.svd, .la.lstsq, .la.lstsq_rcond, .la.pinv, .la.rank
/=============================================================================
-1 "\nTesting .la.svd, .la.lstsq, .la.lstsq_rcond, .la.pinv, .la.rank:";
{[c]
  nm:c`name; A:c`A; b:c`b; m:count A; n:count first A; k:m&n;
  ill:(nm~"longley_16x7") or nm~"hilbert_6x6";
  tol_x:$[ill; 1e-9; 1e-12];
  tol_p:$[ill; 1e-9; 1e-12];
  sd:.la.svd A;
  U:sd`u; svals:sd`s; V:sd`v;
  .tst.assert_equal["svd(",nm,") keys";asc key sd;`s`u`v];
  .tst.assert["svd(",nm,") shapes";(m=count U) and (k=count first U) and (k=count svals) and (n=count V) and k=count first V];
  .tst.assert["svd(",nm,") s descending & finite";(not any (null svals) or 0w=abs svals) and all 0f>=1_deltas svals];
  .tst.assert_approx["svd(",nm,") singular values";.tst._max_rel[svals;c`sv];0f;1e-10];
  .tst.assert_approx["svd(",nm,") U'U=I";.tst._max_err[(flip U) mmu U;.la.eye k];0f;1e-12];
  .tst.assert_approx["svd(",nm,") V'V=I";.tst._max_err[(flip V) mmu V;.la.eye k];0f;1e-12];
  .tst.assert_approx["svd(",nm,") U S V'=A";.tst._max_rel[(U mmu .la.diag_matrix svals) mmu flip V;A];0f;1e-10];
  rk:.la.rank A;
  .tst.assert_equal["rank(",nm,") is long";type rk;-7h];
  .tst.assert_equal["rank(",nm,") value";rk;`long$c`matrix_rank];
  ls:.la.lstsq[A;b];
  .tst.assert_equal["lstsq(",nm,") keys";asc key ls;`rank`sv`x];
  .tst.assert_equal["lstsq(",nm,") rank type";type ls`rank;-7h];
  .tst.assert_equal["lstsq(",nm,") rank";ls`rank;`long$c`rank];
  .tst.assert_approx["lstsq(",nm,") x";.tst._max_comp_rel[ls`x;c`x];0f;$[ill; 1e-8; tol_x]];
  .tst.assert_approx["lstsq(",nm,") sv";.tst._max_rel[ls`sv;c`sv];0f;1e-10];
  pi:.la.pinv A;
  .tst.assert["pinv(",nm,") shape";(n=count pi) and m=count first pi];
  .tst.assert_approx["pinv(",nm,") vs numpy";.tst._max_rel[pi;c`pinv];0f;tol_p];
 } each ref_la`lstsq_cases;

/ 2D RHS for lstsq
ls2d:ref_la`lstsq_2d;
r2d:.la.lstsq[ls2d`A;ls2d`B];
.tst.assert_equal["lstsq 2D rank";r2d`rank;`long$ls2d`rank];
.tst.assert_approx["lstsq 2D X";.tst._max_err[r2d`x;ls2d`X];0f;1e-12];
.tst.assert_approx["lstsq 2D sv";.tst._max_rel[r2d`sv;ls2d`sv];0f;1e-10];

/ Near-singular diag(1, 7e-16): effective rank (rcond=1e-15) vs reported rank (max(m,n)*eps)
ns1:(ref_la`near_singular)`diag_1_7e16;
.tst.assert_equal["near_singular diag rank (reported)";.la.rank ns1`A;`long$ns1`matrix_rank];
r_ns_np:.la.lstsq[ns1`A;ns1`b];
.tst.assert_equal["near_singular diag lstsq default rank";r_ns_np`rank;`long$(ns1`rcond_none)`rank];
.tst.assert_approx["near_singular diag lstsq default x";.tst._max_comp_rel[r_ns_np`x;(ns1`rcond_none)`x];0f;1e-12];
.tst.assert_approx["near_singular diag sv componentwise rel_err";(abs (r_ns_np`sv)-ns1`sv)%ns1`sv;0 0f;1e-12];
.tst.assert_approx["near_singular diag pinv";.tst._max_comp_rel[.la.pinv ns1`A;ns1`pinv];0f;1e-12];
r_ns_null:.la.lstsq_rcond[ns1`A;ns1`b;0n];
.tst.assert_equal["near_singular diag lstsq_rcond[0n] matches lstsq";r_ns_null`rank;`long$(ns1`rcond_none)`rank];
.tst.assert_approx["near_singular diag lstsq_rcond[0n] x";.tst._max_comp_rel[r_ns_null`x;(ns1`rcond_none)`x];0f;1e-12];
r_ns_sm:.la.lstsq_rcond[ns1`A;ns1`b;1e-15];
.tst.assert_equal["near_singular diag lstsq_rcond[1e-15] effective rank";r_ns_sm`rank;`long$(ns1`rcond_1e15)`rank];
.tst.assert_approx["near_singular diag lstsq_rcond[1e-15] matches sm.OLS";.tst._max_err[r_ns_sm`x;ns1`sm_ols_params];0f;1e-12];
.tst.assert_approx["near_singular diag lstsq_rcond[1e-15] x";.tst._max_err[r_ns_sm`x;(ns1`rcond_1e15)`x];0f;1e-12];

/ Near-singular rotated 4x3 (sv = [1, 0.5, 5e-11], cond = 2e10 -> kappa*eps = 4.4e-6): rcond=1e-10 (rank 2) vs rcond=1e-12 (rank 3)
ns2:(ref_la`near_singular)`rotated_4x3;
.tst.assert_equal["near_singular rotated rank";.la.rank ns2`A;`long$ns2`matrix_rank];
r_rot_def:.la.lstsq[ns2`A;ns2`b];
.tst.assert_equal["near_singular rotated default rank";r_rot_def`rank;`long$(ns2`rcond_none)`rank];
.tst.assert_approx["near_singular rotated default x";.tst._max_rel[r_rot_def`x;(ns2`rcond_none)`x];0f;1e-6];
.tst.assert_approx["near_singular rotated default sv";.tst._max_rel[r_rot_def`sv;ns2`sv];0f;1e-10];
.tst.assert_approx["near_singular rotated sv componentwise rel_err";(abs (r_rot_def`sv)-ns2`sv)%ns2`sv;0 0 0f;1e-4];
r_rot_10:.la.lstsq_rcond[ns2`A;ns2`b;1e-10];
.tst.assert_equal["near_singular rotated rcond=1e-10 rank";r_rot_10`rank;`long$(ns2`rcond_1e10)`rank];
.tst.assert_approx["near_singular rotated rcond=1e-10 x";.tst._max_err[r_rot_10`x;(ns2`rcond_1e10)`x];0f;1e-12];
r_rot_12:.la.lstsq_rcond[ns2`A;ns2`b;1e-12];
.tst.assert_equal["near_singular rotated rcond=1e-12 rank";r_rot_12`rank;`long$(ns2`rcond_1e12)`rank];
.tst.assert_approx["near_singular rotated rcond=1e-12 x";.tst._max_rel[r_rot_12`x;(ns2`rcond_1e12)`x];0f;1e-6];
