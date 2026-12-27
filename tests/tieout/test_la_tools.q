/ test_la_tools.q — Tie-out tests for Wave 2: statsmodels tools.linalg & tools.tools
/ Compare against statsmodels 0.14.6 / numpy / scipy reference values in tests/reference/la_tools.json

-1 "\n--- Wave 2: LA Tools (tools.linalg & tools.tools) Tie-Out Tests ---";

ref_lt:.j.k raze read0 `:tests/reference/la_tools.json;

/ Helper: construct unit-diagonal Toeplitz matrix T(r) of size n x n
.tst._toeplitz1:{[r;n]
  {[r;n;i] {[r;i;j] $[i=j; 1f; r (abs i-j)-1]}[r;i;] each til n}[r;n;] each til n
 };

/=============================================================================
/ 1. .la.logdet_symm
/=============================================================================
-1 "\nTesting .la.logdet_symm:";
{[c]
  nm:c`name; A:c`A; exp_ld:`float$c`logdet;
  .tst.assert_approx["logdet_symm(",nm,") default";.la.logdet_symm[A;()!()];exp_ld;1e-10];
  .tst.assert_approx["logdet_symm(",nm,") check_symm=1b";.la.logdet_symm[A;enlist[`check_symm]!enlist 1b];exp_ld;1e-10];
  .tst.assert_approx["logdet_symm(",nm,") check_symm=1b tol=0";.la.logdet_symm[A;`check_symm`tol!(1b;0f)];exp_ld;1e-10];
 } each ref_lt`logdet_symm;

/=============================================================================
/ 2. .la.matrix_sqrt
/=============================================================================
-1 "\nTesting .la.matrix_sqrt:";
ms:ref_lt`matrix_sqrt;

/ 2a. SPD 4x4
ms_spd:ms`spd_4x4;
A_spd:ms_spd`A; inv_spd:ms_spd`inv_A;
R_spd_def:.la.matrix_sqrt[A_spd;()!()];
.tst.assert_equal["matrix_sqrt(spd) default shape";.tst._shape R_spd_def;`long$(ms_spd`default)`shape];
.tst.assert_approx["matrix_sqrt(spd) default R'R=A";.tst._max_err[(flip R_spd_def) mmu R_spd_def;A_spd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(spd) default |R| vs sm";.tst._max_err[abs R_spd_def;abs (ms_spd`default)`R];0f;1e-10];

R_spd_inv:.la.matrix_sqrt[A_spd;enlist[`inverse]!enlist 1b];
.tst.assert_equal["matrix_sqrt(spd) inverse shape";.tst._shape R_spd_inv;`long$(ms_spd`inverse)`shape];
.tst.assert_approx["matrix_sqrt(spd) inverse R'R=inv(A)";.tst._max_err[(flip R_spd_inv) mmu R_spd_inv;inv_spd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(spd) inverse |R| vs sm";.tst._max_err[abs R_spd_inv;abs (ms_spd`inverse)`R];0f;1e-10];

R_spd_full:.la.matrix_sqrt[A_spd;enlist[`full]!enlist 1b];
.tst.assert_equal["matrix_sqrt(spd) full shape";.tst._shape R_spd_full;`long$(ms_spd`full)`shape];
.tst.assert_approx["matrix_sqrt(spd) full symmetric";.tst._max_err[R_spd_full;flip R_spd_full];0f;1e-10];
.tst.assert_approx["matrix_sqrt(spd) full R'R=A";.tst._max_err[(flip R_spd_full) mmu R_spd_full;A_spd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(spd) full vs sm";.tst._max_err[R_spd_full;(ms_spd`full)`R];0f;1e-10];

R_spd_fi:.la.matrix_sqrt[A_spd;`inverse`full!(1b;1b)];
.tst.assert_equal["matrix_sqrt(spd) full+inv shape";.tst._shape R_spd_fi;`long$(ms_spd`full_inverse)`shape];
.tst.assert_approx["matrix_sqrt(spd) full+inv symmetric";.tst._max_err[R_spd_fi;flip R_spd_fi];0f;1e-10];
.tst.assert_approx["matrix_sqrt(spd) full+inv R'R=inv(A)";.tst._max_err[(flip R_spd_fi) mmu R_spd_fi;inv_spd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(spd) full+inv vs sm";.tst._max_err[R_spd_fi;(ms_spd`full_inverse)`R];0f;1e-10];

/ 2b. Rank-deficient PSD 4x4 (rank 2)
ms_rd:ms`psd_rdef_4x4;
A_rd:ms_rd`A; pinv_rd:ms_rd`pinv_A;
R_rd_def:.la.matrix_sqrt[A_rd;()!()];
.tst.assert_equal["matrix_sqrt(rdef) default shape";.tst._shape R_rd_def;`long$(ms_rd`default)`shape];
.tst.assert_approx["matrix_sqrt(rdef) default R'R=A";.tst._max_err[(flip R_rd_def) mmu R_rd_def;A_rd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(rdef) default |R| vs sm";.tst._max_err[abs R_rd_def;abs (ms_rd`default)`R];0f;1e-10];

R_rd_inv:.la.matrix_sqrt[A_rd;enlist[`inverse]!enlist 1b];
.tst.assert_equal["matrix_sqrt(rdef) inverse shape";.tst._shape R_rd_inv;`long$(ms_rd`inverse)`shape];
.tst.assert_approx["matrix_sqrt(rdef) inverse R'R=pinv(A)";.tst._max_err[(flip R_rd_inv) mmu R_rd_inv;pinv_rd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(rdef) inverse |R| vs sm";.tst._max_err[abs R_rd_inv;abs (ms_rd`inverse)`R];0f;1e-10];

R_rd_full:.la.matrix_sqrt[A_rd;enlist[`full]!enlist 1b];
.tst.assert_equal["matrix_sqrt(rdef) full shape";.tst._shape R_rd_full;`long$(ms_rd`full)`shape];
.tst.assert_approx["matrix_sqrt(rdef) full symmetric";.tst._max_err[R_rd_full;flip R_rd_full];0f;1e-10];
.tst.assert_approx["matrix_sqrt(rdef) full R'R=A";.tst._max_err[(flip R_rd_full) mmu R_rd_full;A_rd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(rdef) full vs sm";.tst._max_err[R_rd_full;(ms_rd`full)`R];0f;1e-10];

R_rd_fi:.la.matrix_sqrt[A_rd;`inverse`full!(1b;1b)];
.tst.assert_equal["matrix_sqrt(rdef) full+inv shape";.tst._shape R_rd_fi;`long$(ms_rd`full_inverse)`shape];
.tst.assert_approx["matrix_sqrt(rdef) full+inv symmetric";.tst._max_err[R_rd_fi;flip R_rd_fi];0f;1e-10];
.tst.assert_approx["matrix_sqrt(rdef) full+inv R'R=pinv(A)";.tst._max_err[(flip R_rd_fi) mmu R_rd_fi;pinv_rd];0f;1e-10];
.tst.assert_approx["matrix_sqrt(rdef) full+inv vs sm";.tst._max_err[R_rd_fi;(ms_rd`full_inverse)`R];0f;1e-10];

/ 2c. PSD with small singular values + custom threshold + nullspace
ms_sm:ms`psd_small_sv_4x4;
A_sm:ms_sm`A; thr_sm:`float$ms_sm`threshold;
R_sm_def:.la.matrix_sqrt[A_sm;enlist[`threshold]!enlist thr_sm];
.tst.assert_equal["matrix_sqrt(small_sv) default shape";.tst._shape R_sm_def;`long$(ms_sm`default)`shape];
.tst.assert_approx["matrix_sqrt(small_sv) default R'R=S_hi";.tst._max_err[(flip R_sm_def) mmu R_sm_def;ms_sm`S_hi];0f;1e-10];
.tst.assert_approx["matrix_sqrt(small_sv) default |R| vs sm";.tst._max_err[abs R_sm_def;abs (ms_sm`default)`R];0f;1e-10];

R_sm_ns:.la.matrix_sqrt[A_sm;`nullspace`threshold!(1b;thr_sm)];
.tst.assert_equal["matrix_sqrt(small_sv) nullspace shape";.tst._shape R_sm_ns;`long$(ms_sm`nullspace)`shape];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace R'R=S_lo";.tst._max_err[(flip R_sm_ns) mmu R_sm_ns;ms_sm`S_lo];0f;1e-10];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace |R| vs sm";.tst._max_err[abs R_sm_ns;abs (ms_sm`nullspace)`R];0f;1e-10];

R_sm_nsf:.la.matrix_sqrt[A_sm;`nullspace`full`threshold!(1b;1b;thr_sm)];
.tst.assert_equal["matrix_sqrt(small_sv) nullspace+full shape";.tst._shape R_sm_nsf;`long$(ms_sm`nullspace_full)`shape];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+full symmetric";.tst._max_err[R_sm_nsf;flip R_sm_nsf];0f;1e-10];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+full R'R=S_lo";.tst._max_err[(flip R_sm_nsf) mmu R_sm_nsf;ms_sm`S_lo];0f;1e-10];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+full vs sm";.tst._max_err[R_sm_nsf;(ms_sm`nullspace_full)`R];0f;1e-10];

R_sm_nsi:.la.matrix_sqrt[A_sm;`nullspace`inverse`threshold!(1b;1b;thr_sm)];
.tst.assert_equal["matrix_sqrt(small_sv) nullspace+inv shape";.tst._shape R_sm_nsi;`long$(ms_sm`nullspace_inverse)`shape];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+inv R'R=S_lo_inv";.tst._max_rel[(flip R_sm_nsi) mmu R_sm_nsi;ms_sm`S_lo_inv];0f;1e-8];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+inv |R| vs sm";.tst._max_rel[abs R_sm_nsi;abs (ms_sm`nullspace_inverse)`R];0f;1e-8];

R_sm_nsfi:.la.matrix_sqrt[A_sm;`nullspace`inverse`full`threshold!(1b;1b;1b;thr_sm)];
.tst.assert_equal["matrix_sqrt(small_sv) nullspace+inv+full shape";.tst._shape R_sm_nsfi;`long$(ms_sm`nullspace_full_inverse)`shape];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+inv+full symmetric";.tst._max_rel[R_sm_nsfi;flip R_sm_nsfi];0f;1e-10];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+inv+full R'R=S_lo_inv";.tst._max_rel[(flip R_sm_nsfi) mmu R_sm_nsfi;ms_sm`S_lo_inv];0f;1e-8];
.tst.assert_approx["matrix_sqrt(small_sv) nullspace+inv+full vs sm";.tst._max_rel[R_sm_nsfi;(ms_sm`nullspace_full_inverse)`R];0f;1e-8];

/=============================================================================
/ 3. .la.stationary_solve
/=============================================================================
-1 "\nTesting .la.stationary_solve:";
{[c]
  nm:c`name; rv:c`r; bv:c`b; xv:c`x;
  act:.la.stationary_solve[rv;bv];
  .tst.assert_equal["stationary_solve(",nm,") shape";.tst._shape act;.tst._shape xv];
  .tst.assert_approx["stationary_solve(",nm,") vs sm";.tst._max_rel[act;xv];0f;1e-10];
  T:.tst._toeplitz1[rv;count bv];
  .tst.assert_approx["stationary_solve(",nm,") T*x=b";.tst._max_rel[T mmu act;bv];0f;1e-10];
 } each ref_lt`stationary_solve;

/=============================================================================
/ 4. .la.transf_constraints
/=============================================================================
-1 "\nTesting .la.transf_constraints:";
{[c]
  nm:c`name; C:c`C; sh:`long$c`shape;
  T:.la.transf_constraints C;
  .tst.assert_equal["transf_constraints(",nm,") shape";.tst._shape T;sh];
  $[0=sh 1;
    .tst.assert_equal["transf_constraints(",nm,") empty rows";T;(sh 0)#enlist `float$()];
    [.tst.assert_approx["transf_constraints(",nm,") C*T=0";.tst._max_err[C mmu T;(count C)#enlist (sh 1)#0f];0f;1e-12];
     .tst.assert_approx["transf_constraints(",nm,") T'T=I";.tst._max_err[(flip T) mmu T;.la.eye sh 1];0f;1e-12];
     .tst.assert_approx["transf_constraints(",nm,") TT'=proj";.tst._max_err[T mmu flip T;c`proj];0f;1e-10]]];
 } each ref_lt`transf_constraints;

/=============================================================================
/ 5. .la.pinv_ext
/=============================================================================
-1 "\nTesting .la.pinv_ext:";
{[c]
  nm:c`name; A:c`A; rc:`float$c`rcond;
  res:.la.pinv_ext[A;rc];
  .tst.assert_equal["pinv_ext(",nm,") keys";asc key res;`pinv`sv];
  .tst.assert_equal["pinv_ext(",nm,") pinv shape";.tst._shape res`pinv;.tst._shape c`pinv];
  .tst.assert_approx["pinv_ext(",nm,") sv";.tst._max_rel[res`sv;c`sv];0f;1e-10];
  tol_p:$[nm~"rotated_4x3_1e12"; 1e-5; 1e-10];
  tol_sv:$[nm like "rotated_4x3_*"; 1e-5; 1e-10];
  sv_e:c`sv; s0:first sv_e;
  pos:$[0f=s0; `long$(); where 0f<sv_e-1e-12*s0];
  if[0<count pos;
    .tst.assert_approx["pinv_ext(",nm,") sv elem rel";max (abs (res`sv)[pos]-sv_e pos)%sv_e pos;0f;tol_sv]];
  .tst.assert_approx["pinv_ext(",nm,") pinv";.tst._max_rel[res`pinv;c`pinv];0f;tol_p];
  if[nm~"rotated_4x3_1e12";
    Ap:res`pinv;
    .tst.assert_approx["pinv_ext(rotated_4x3_1e12) A A+ A = A";.tst._max_rel[(A mmu Ap) mmu A;A];0f;1e-6];
    .tst.assert_approx["pinv_ext(rotated_4x3_1e12) A+ A A+ = A+";.tst._max_rel[(Ap mmu A) mmu Ap;Ap];0f;1e-6];
    .tst.assert_approx["pinv_ext(rotated_4x3_1e12) (A A+)' = A A+";.tst._max_rel[A mmu Ap;flip A mmu Ap];0f;1e-6];
    .tst.assert_approx["pinv_ext(rotated_4x3_1e12) (A+ A)' = A+ A";.tst._max_rel[Ap mmu A;flip Ap mmu A];0f;2e-6]];
 } each ref_lt`pinv_ext;

/ Default rcond=0n matches rcond=1e-15
pe_ns:first (ref_lt`pinv_ext) where "diag_1_7e16_default"~/:(ref_lt`pinv_ext)`name;
res_def:.la.pinv_ext[pe_ns`A;0n];
.tst.assert_approx["pinv_ext default rcond=0n matches 1e-15";.tst._max_err[res_def`pinv;pe_ns`pinv];0f;1e-12];
.tst.assert_approx["pinv_ext default rcond=0n sv";.tst._max_rel[res_def`sv;pe_ns`sv];0f;1e-12];

/=============================================================================
/ 6. .la.matrix_rank
/=============================================================================
-1 "\nTesting .la.matrix_rank:";
{[c]
  nm:c`name; A:c`A;
  r_def:.la.matrix_rank[A;()!()];
  .tst.assert_equal["matrix_rank(",nm,") default type";type r_def;-7h];
  .tst.assert_equal["matrix_rank(",nm,") default=qr";r_def;`long$c`qr];
  {[nm;A;c;m]
    r:.la.matrix_rank[A;enlist[`method]!enlist m];
    .tst.assert_equal["matrix_rank(",nm,",",string[m],") type";type r;-7h];
    .tst.assert_equal["matrix_rank(",nm,",",string[m],")";r;`long$c m];
   }[nm;A;c;] each `qr`svd`ip;
 } each ref_lt`matrix_rank;

{[c]
  nm:c`name; A:c`A; tv:c`tol;
  {[nm;A;c;tv;m]
    opts:$[null tv; enlist[`method]!enlist m; `method`tol!(m;tv)];
    r:.la.matrix_rank[A;opts];
    .tst.assert_equal["matrix_rank_tol(",nm,",",string[m],") type";type r;-7h];
    .tst.assert_equal["matrix_rank_tol(",nm,",",string[m],")";r;`long$c m];
   }[nm;A;c;tv;] each `qr`svd`ip;
 } each ref_lt`matrix_rank_tol;

/ Pivoted QR handles proportional leading columns cleanly (documenting sm unpivoted QR divergence)
mr_piv:ref_lt`matrix_rank_pivoted_qr;
.tst.assert_equal["matrix_rank(wide_prop_2x4) qr pivoted exact";.la.matrix_rank[mr_piv`A;enlist[`method]!enlist `qr];`long$mr_piv`exact_rank];
.tst.assert_equal["matrix_rank(wide_prop_2x4) svd";.la.matrix_rank[mr_piv`A;enlist[`method]!enlist `svd];`long$mr_piv`svd];
.tst.assert_equal["matrix_rank(wide_prop_2x4) ip";.la.matrix_rank[mr_piv`A;enlist[`method]!enlist `ip];`long$mr_piv`ip];

/=============================================================================
/ 7. .la.fullrank
/=============================================================================
-1 "\nTesting .la.fullrank:";
{[c]
  nm:c`name; A:c`A; sh:`long$c`shape; rv:c`r;
  opts:$[null rv; ()!(); enlist[`r]!enlist `long$rv];
  U:.la.fullrank[A;opts];
  .tst.assert_equal["fullrank(",nm,") shape";.tst._shape U;sh];
  .tst.assert_approx["fullrank(",nm,") U'U=I";.tst._max_err[(flip U) mmu U;.la.eye sh 1];0f;1e-12];
  P:U mmu flip U;
  .tst.assert_approx["fullrank(",nm,") UU'=proj";.tst._max_err[P;c`proj];0f;1e-10];
  if[null rv;
    .tst.assert_approx["fullrank(",nm,") UU'A=A";.tst._max_err[P mmu A;A];0f;1e-10]];
 } each ref_lt`fullrank;

/=============================================================================
/ 8. .la.isestimable
/=============================================================================
-1 "\nTesting .la.isestimable:";
{[c]
  nm:c`name;
  act:.la.isestimable[c`C;c`D];
  .tst.assert_equal["isestimable(",nm,") type";type act;-1h];
  .tst.assert_equal["isestimable(",nm,")";act;c`expected];
 } each ref_lt`isestimable;
