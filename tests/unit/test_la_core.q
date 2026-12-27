/ test_la_core.q — Unit & validation tests for Wave 1: .la core & .special erf/erfc substrate

-1 "\n--- Wave 1: LA Core & Special erf/erfc Unit Tests ---";

/=============================================================================
/ 1. .special.erf / erfc / erfinv / erfcinv + pnorm / qnorm edge cases & validation
/=============================================================================
-1 "\nTesting .special erf/erfc/erfinv/erfcinv unit & validation:";

/ Internal dense [-8, 8] (201 points) check: monotonicity, symmetry, pnorm/erfc identity
dense_x:-8f+0.08*til 201;
dense_erf:.special.erf dense_x;
dense_erfc:.special.erfc dense_x;
dense_p:.dist.pnorm[dense_x;0f;1f];
.tst.assert["dense erf finite & monotone non-decreasing";(not any (null dense_erf) or 0w=abs dense_erf) and all 0f<=1_deltas dense_erf];
.tst.assert["dense erfc finite & monotone non-increasing";(not any (null dense_erfc) or 0w=abs dense_erfc) and all 0f>=1_deltas dense_erfc];
.tst.assert_approx["dense erf odd symmetry";dense_erf;neg reverse dense_erf;1e-15];
.tst.assert_approx["dense erf+erfc=1";dense_erf+dense_erfc;(count dense_x)#1f;1e-15];
.tst.assert_approx["dense pnorm=0.5*erfc(-x/sqrt 2)";dense_p;0.5*.special.erfc (neg dense_x)%sqrt 2f;1e-14];

/ Scalar, integer, empty, null, and infinity semantics
.tst.assert_equal["erf(0f) = 0f";.special.erf 0f;0f];
.tst.assert_equal["erf(0) int = 0f";.special.erf 0;0f];
.tst.assert_equal["erfc(0f) = 1f";.special.erfc 0f;1f];
.tst.assert_equal["erf(0n) = 0n";.special.erf 0n;0n];
.tst.assert_equal["erfc(0n) = 0n";.special.erfc 0n;0n];
.tst.assert_equal["erf(0w) = 1f";.special.erf 0w;1f];
.tst.assert_equal["erf(-0w) = -1f";.special.erf -0w;-1f];
.tst.assert_equal["erfc(0w) = 0f";.special.erfc 0w;0f];
.tst.assert_equal["erfc(-0w) = 2f";.special.erfc -0w;2f];
.tst.assert_equal["erf(0W) = 1f";.special.erf 0W;1f];
.tst.assert_equal["erfc(0W) = 0f";.special.erfc 0W;0f];
.tst.assert_equal["erf/erfc finite cutoff & overflow";(.special.erf -27.3 27.3 -1e200 1e200f;.special.erfc -27.3 27.3 -1e200 1e200f);(-1 1 -1 1f;2 0 2 0f)];
.tst.assert_equal["erf/erfc int inf & 0N";(.special.erf (-0W;0Wi;-0Wh;0N);.special.erfc (-0W;0Wi;-0Wh;0N));(-1 1 -1 0nf;2 0 2 0nf)];
.tst.assert_equal["erf(empty) returns float[]";.special.erf `float$();`float$()];
.tst.assert_equal["erfc(empty) returns float[]";.special.erfc ();`float$()];
.tst.assert_equal["erfinv(0f) = 0f";.special.erfinv 0f;0f];
.tst.assert_equal["erfinv(1f) = 0w";.special.erfinv 1f;0w];
.tst.assert_equal["erfinv(-1f) = -0w";.special.erfinv -1f;-0w];
.tst.assert_equal["erfinv(0n) = 0n";.special.erfinv 0n;0n];
.tst.assert_equal["erfinv(empty) returns float[]";.special.erfinv ();`float$()];
.tst.assert_equal["erfcinv(1f) = 0f";.special.erfcinv 1f;0f];
.tst.assert_equal["erfcinv(0f) = 0w";.special.erfcinv 0f;0w];
.tst.assert_equal["erfcinv(2f) = -0w";.special.erfcinv 2f;-0w];
.tst.assert_equal["erfcinv(0n) = 0n";.special.erfcinv 0n;0n];
.tst.assert_equal["erfcinv(empty) returns float[]";.special.erfcinv ();`float$()];
.tst.assert_equal["erfinv(-1 0 1) int vec";.special.erfinv -1 0 1;-0w 0 0wf];
.tst.assert_equal["erfcinv(0 1 2) int vec";.special.erfcinv 0 1 2;0w 0 -0wf];
.tst.assert_equal["erfinv(0N) = 0n";.special.erfinv 0N;0n];
.tst.assert_equal["erfcinv(0N) = 0n";.special.erfcinv 0N;0n];
.tst.assert_equal["qnorm(empty float[]) returns float[]";.dist.qnorm[`float$();0f;1f];`float$()];
.tst.assert_equal["qnorm(()) returns float[]";.dist.qnorm[();0f;1f];`float$()];

/ Round-trip identities (tight 1e-14 in well-conditioned domain; 1e-12 at |x|=3 where float64 ULP*deriv ~ 4e-13)
rt_x_mid:-1.5 -0.25 0 0.25 1.5;
rt_x_erfc:-1.5 -0.25 0 0.25 1.5 3f;
.tst.assert_approx["erfinv(erf(x)) mid round-trip";.special.erfinv .special.erf rt_x_mid;"f"$rt_x_mid;1e-14];
.tst.assert_approx["erfinv(erf(x)) tail round-trip";.special.erfinv .special.erf -3 3f;-3 3f;1e-12];
.tst.assert_approx["erfcinv(erfc(x)) mid/pos round-trip";.special.erfcinv .special.erfc rt_x_erfc;rt_x_erfc;1e-14];
.tst.assert_approx["erfcinv(erfc(x)) neg-tail round-trip";.special.erfcinv .special.erfc enlist -3f;enlist -3f;1e-12];
rt_p:0.0001 0.025 0.1 0.5 0.9 0.975 0.9999;
.tst.assert_approx["pnorm(qnorm(p)) round-trip";.dist.pnorm[.dist.qnorm[rt_p;0f;1f];0f;1f];rt_p;1e-14];
.tst.assert_approx["qnorm non-standard (mu=5, sigma=2)";.dist.qnorm[0.975;5f;2f];5f+2f*.dist.qnorm[0.975;0f;1f];1e-14];
.tst.assert_equal["qnorm(0.5; 0; 1) exact 0";.dist.qnorm[0.5;0f;1f];0f];
.tst.assert_approx["qnorm_scalar non-standard 1e-12";.dist.qnorm_scalar[0.025;5;2];5f+2f*.dist.qnorm[0.025;0f;1f];1e-12];
.tst.assert_equal["qnorm_scalar p=0.5 exact mu";.dist.qnorm_scalar[0.5;5;2];5f];
.tst.assert_approx["qnorm affine overflow (-1e308, 1e308)";.dist.pnorm[.dist.qnorm[0.975;-1e308;1e308];-1e308;1e308];0.975;1e-12];
.tst.assert_approx["pnorm mixed long/float above 2^53";.dist.pnorm[9007199254740993;9007199254740992f;1f];.dist.pnorm[1f;0f;1f];1e-14];
.tst.assert_approx["pnorm mixed float/long above 2^53";.dist.pnorm[9007199254740992f;9007199254740993;1f];.dist.pnorm[-1f;0f;1f];1e-14];

/ Tightened gammainc precision (1e-15 convergence tolerance; kills reverting 1e-15 -> 1e-12)
.tst.assert_approx["gammainc(0.5, 1.0) vs erf(1)";.special.gammainc[0.5;1f];.special.erf 1f;1e-14];
.tst.assert_approx["gammainc(0.5, 4.0) vs erf(2)";.special.gammainc[0.5;4f];.special.erf 2f;1e-14];
.tst.assert_approx["gammainc_series+cf(50, 50) = 1 (1e-15 tol)";.special.gammainc_series[50f;50f]+.special.gammainc_cf[50f;50f];1f;5e-14];

/ Validation for .special.*
.tst.assert_throws["erf string throws invalid_arg";{.special.erf "abc"}];
.tst.assert_throws["erf 2D matrix throws invalid_arg";{.special.erf (1 2f;3 4f)}];
.tst.assert_throws["erfc symbol throws invalid_arg";{.special.erfc `a}];
.tst.assert_throws["erfinv > 1 throws invalid_arg";{.special.erfinv 1.01}];
.tst.assert_throws["erfinv < -1 throws invalid_arg";{.special.erfinv -1.01}];
.tst.assert_throws["erfinv vector with out-of-range throws";{.special.erfinv 0.5 1.5}];
.tst.assert_throws["erfinv string throws invalid_arg";{.special.erfinv "a"}];
.tst.assert_throws["erfcinv < 0 throws invalid_arg";{.special.erfcinv -0.01}];
.tst.assert_throws["erfcinv > 2 throws invalid_arg";{.special.erfcinv 2.01}];
.tst.assert_throws["erfcinv symbol throws invalid_arg";{.special.erfcinv `x}];
.tst.assert_throws["erfinv(1+1e-15) throws";{.special.erfinv 1f+1e-15}];
.tst.assert_throws["erfinv(-1-1e-15) throws";{.special.erfinv -1f-1e-15}];
.tst.assert_throws["erfinv(0w) throws";{.special.erfinv 0w}];
.tst.assert_throws["erfinv(0W) throws";{.special.erfinv 0W}];
.tst.assert_throws["erfinv(0Wi) throws";{.special.erfinv 0Wi}];
.tst.assert_throws["erfinv(0Wh) throws";{.special.erfinv 0Wh}];
.tst.assert_throws["erfcinv(2+1e-15) throws";{.special.erfcinv 2f+1e-15}];
.tst.assert_throws["erfcinv(-1e-15) throws";{.special.erfcinv -1e-15}];
.tst.assert_throws["erfcinv(0w) throws";{.special.erfcinv 0w}];
.tst.assert_throws["erfcinv(0W) throws";{.special.erfcinv 0W}];
.tst.assert_throws["erfcinv(0Wi) throws";{.special.erfcinv 0Wi}];
.tst.assert_throws["erfcinv(0Wh) throws";{.special.erfcinv 0Wh}];
.tst.assert_throws["erfcinv(-0w) throws";{.special.erfcinv -0w}];
.tst.assert_throws["erfcinv bad vector throws";{.special.erfcinv 0.5 2.5}];
.tst.assert_throws["qnorm vector with 0n throws";{.dist.qnorm[0.5 0n;0f;1f]}];
.tst.assert_throws["qnorm vector with 1f throws";{.dist.qnorm[0.5 1f;0f;1f]}];
.tst.assert_throws["qnorm empty with bad sigma throws";{.dist.qnorm[`float$();0f;-1f]}];
.tst.assert_throws["qnorm empty with bad mu throws";{.dist.qnorm[`float$();0w;1f]}];
.tst.assert_throws["qnorm string throws invalid_arg";{.dist.qnorm["abc";0f;1f]}];
.tst.assert_throws["qnorm symbol throws invalid_arg";{.dist.qnorm[`a;0f;1f]}];
.tst.assert_throws["qnorm 2D matrix throws invalid_arg";{.dist.qnorm[(0.25 0.75;0.1 0.9);0f;1f]}];
.tst.assert_throws["qnorm p=0n throws invalid_arg";{.dist.qnorm[0n;0f;1f]}];
.tst.assert_throws["qnorm p=0N throws invalid_arg";{.dist.qnorm[0N;0f;1f]}];
.tst.assert_throws["qnorm p=0w throws invalid_arg";{.dist.qnorm[0w;0f;1f]}];
.tst.assert_throws["qnorm p=-0w throws invalid_arg";{.dist.qnorm[-0w;0f;1f]}];
.tst.assert_throws["qnorm p=0W throws invalid_arg";{.dist.qnorm[0W;0f;1f]}];
.tst.assert_throws["qnorm p=1+1e-15 throws invalid_arg";{.dist.qnorm[1f+1e-15;0f;1f]}];
.tst.assert_throws["qnorm mu=0n throws invalid_arg";{.dist.qnorm[0.5;0n;1f]}];
.tst.assert_throws["qnorm mu=0w throws invalid_arg";{.dist.qnorm[0.5;0w;1f]}];
.tst.assert_throws["qnorm mu=0W throws invalid_arg";{.dist.qnorm[0.5;0W;1f]}];
.tst.assert_throws["qnorm sigma=0w throws invalid_arg";{.dist.qnorm[0.5;0f;0w]}];
.tst.assert_throws["qnorm sigma=0W throws invalid_arg";{.dist.qnorm[0.5;0f;0W]}];
.tst.assert_throws["qnorm vector sigma throws invalid_arg";{.dist.qnorm[0.5;0f;1 2f]}];
.tst.assert_throws["qnorm_scalar vector p throws invalid_arg";{.dist.qnorm_scalar[0.25 0.75;0f;1f]}];
.tst.assert_throws["qnorm_scalar string mu throws invalid_arg";{.dist.qnorm_scalar[0.5;"a";1f]}];
.tst.assert_throws["qnorm_scalar bad sigma throws";{.dist.qnorm_scalar[0.5;0f;-1f]}];
.tst.assert_throws["qnorm_scalar p=1 throws";{.dist.qnorm_scalar[1f;0f;1f]}];

/=============================================================================
/ 2. .la.qr and .la.qr_full edge cases & validation
/=============================================================================
-1 "\nTesting .la.qr and .la.qr_full edge cases:";
qr1:.la.qr enlist enlist 5f;
.tst.assert_approx["qr 1x1 QR=A";(qr1`q) mmu qr1`r;enlist enlist 5f;1e-14];
qr14:.la.qr enlist 1 2 3 4f;
.tst.assert["qr 1x4 shapes";(1=count qr14`q) and (1=count first qr14`q) and (1=count qr14`r) and 4=count first qr14`r];
.tst.assert_approx["qr 1x4 QR=A";(qr14`q) mmu qr14`r;enlist 1 2 3 4f;1e-14];
qr41:.la.qr (enlist 1f;enlist 2f;enlist 3f;enlist 4f);
.tst.assert["qr 4x1 thin shapes";(4=count qr41`q) and (1=count first qr41`q) and (1=count qr41`r) and 1=count first qr41`r];
.tst.assert_approx["qr 4x1 thin Q'Q=I";(flip qr41`q) mmu qr41`q;enlist enlist 1f;1e-14];
.tst.assert_approx["qr 4x1 thin QR=A";(qr41`q) mmu qr41`r;(enlist 1f;enlist 2f;enlist 3f;enlist 4f);1e-14];
qrf41:.la.qr_full (enlist 1f;enlist 2f;enlist 3f;enlist 4f);
.tst.assert["qr_full 4x1 shapes";(4=count qrf41`q) and (4=count first qrf41`q) and (4=count qrf41`r) and 1=count first qrf41`r];
.tst.assert_approx["qr_full 4x1 Q'Q=I";(flip qrf41`q) mmu qrf41`q;.la.eye 4;1e-14];
.tst.assert_approx["qr_full 4x1 QR=A";(qrf41`q) mmu qrf41`r;(enlist 1f;enlist 2f;enlist 3f;enlist 4f);1e-14];
qrz:.la.qr (0 0f;0 0f;0 0f);
.tst.assert_approx["qr zero 3x2 Q'Q=I";(flip qrz`q) mmu qrz`q;.la.eye 2;1e-14];
.tst.assert_approx["qr zero 3x2 QR=0";(qrz`q) mmu qrz`r;(0 0f;0 0f;0 0f);1e-14];
qri:.la.qr ((1;2);(3;4);(5;6));
.tst.assert_approx["qr integer 3x2 QR=A";(qri`q) mmu qri`r;(1 2f;3 4f;5 6f);1e-13];
A_dmax:(1e308 1e308;1e308 0.5e308);
qr_dmax:.la.qr A_dmax;
.tst.assert["qr near-DBL_MAX finite";(not any (null raze qr_dmax`r) or 0w=abs raze qr_dmax`r) and not any (null raze qr_dmax`q) or 0w=abs raze qr_dmax`q];
.tst.assert_approx["qr near-DBL_MAX Q'Q=I";(flip qr_dmax`q) mmu qr_dmax`q;.la.eye 2;1e-14];
.tst.assert_approx["qr near-DBL_MAX QR=A scaled";((qr_dmax`q) mmu (qr_dmax`r)%1e308);A_dmax%1e308;1e-14];
A_qf_hi:(1e308 0.5e308;1e308 -0.5e308;0.5e308 1e308);
qrf_hi:.la.qr_full A_qf_hi;
.tst.assert_approx["qr_full 3x2 1e308 Q'Q=I";(flip qrf_hi`q) mmu qrf_hi`q;.la.eye 3;1e-14];
.tst.assert_approx["qr_full 3x2 1e308 QR=A scaled";(qrf_hi`q) mmu (qrf_hi`r)%1e308;A_qf_hi%1e308;1e-14];
A_qf_sub:(2e-312 1e-312;2e-312 -1e-312;1e-312 2e-312);
qrf_sub:.la.qr_full A_qf_sub;
.tst.assert_approx["qr_full 3x2 1e-312 Q'Q=I";(flip qrf_sub`q) mmu qrf_sub`q;.la.eye 3;1e-14];
.tst.assert_approx["qr_full 3x2 1e-312 QR=A scaled";(qrf_sub`q) mmu (qrf_sub`r)%1e-312;A_qf_sub%1e-312;1e-11];
qrfz:.la.qr_full (0 0f;0 0f;0 0f);
.tst.assert_approx["qr_full zero 3x2 Q'Q=I";(flip qrfz`q) mmu qrfz`q;.la.eye 3;1e-14];
A_excol:.la.diag_matrix 1e200 1e-200;
qr_excol:.la.qr A_excol;
.tst.assert_approx["qr diag(1e200,1e-200) preserves tiny col";(.la.diag qr_excol`r)%1e200 1e-200;1 1f;1e-14];

.tst.assert_throws["qr empty throws invalid_arg";{.la.qr ()}];
.tst.assert_throws["qr 1D vector throws invalid_arg";{.la.qr 1 2 3f}];
.tst.assert_throws["qr ragged throws invalid_arg";{.la.qr (1 2f;enlist 3f)}];
.tst.assert_throws["qr non-finite 0n throws";{.la.qr (1 0n;0 1f)}];
.tst.assert_throws["qr non-finite 0W throws";{.la.qr ((0W;1);(0;1))}];
.tst.assert_throws["qr_full empty throws invalid_arg";{.la.qr_full ()}];
.tst.assert_throws["qr m x 0 empty rows throws";{.la.qr (();())}];

/=============================================================================
/ 3. .la.solve_tri and .la.solve_tri_lower edge cases & validation
/=============================================================================
-1 "\nTesting .la.solve_tri and .la.solve_tri_lower edge cases:";
.tst.assert_approx["solve_tri 1x1";.la.solve_tri[enlist enlist 4f;enlist 12f];enlist 3f;1e-14];
.tst.assert_approx["solve_tri_lower 1x1";.la.solve_tri_lower[enlist enlist 4f;enlist 12f];enlist 3f;1e-14];
.tst.assert_equal["solve_tri 1x1 2D 1x2";.la.solve_tri[enlist enlist 4f;enlist 8 12f];enlist 2 3f];
.tst.assert_equal["solve_tri 1x1 2D 1x1";.la.solve_tri[enlist enlist 4f;enlist enlist 12f];enlist enlist 3f];
.tst.assert_equal["solve_tri_lower 1x1 2D 1x2";.la.solve_tri_lower[enlist enlist 4f;enlist 8 12f];enlist 2 3f];
.tst.assert_equal["solve_tri 2x2 2D 2x1";.la.solve_tri[(2 4f;0 2f);(enlist 10f;enlist 4f)];(enlist 1f;enlist 2f)];
.tst.assert_approx["solve_tri near-DBL_MAX scaled";.la.solve_tri[(1e308 1e308;0 1e307);1e308 2e307];-1 2f;1e-12];
.tst.assert_approx["solve_tri tiny scaled";(.la.solve_tri[(1e-200 1e-200;0 1f);0 1e-200])%1e-200;-1 1f;1e-12];
.tst.assert_approx["solve_tri_lower near-DBL_MAX scaled";.la.solve_tri_lower[(1e307 0f;1e308 1e308);2e307 1e308];2 -1f;1e-12];
/ Ignores opposite triangle (matches scipy.linalg.solve_triangular)
.tst.assert_approx["solve_tri ignores lower triangle";.la.solve_tri[(2 3f;999 4f);8 8f];1 2f;1e-14];
.tst.assert_approx["solve_tri_lower ignores upper triangle";.la.solve_tri_lower[(2 999f;3 4f);4 14f];2 2f;1e-14];
.tst.assert_throws["solve_tri singular diag throws";{.la.solve_tri[(1 2f;0 0f);1 2f]}];
.tst.assert_throws["solve_tri_lower singular diag throws";{.la.solve_tri_lower[(0 0f;2 1f);1 2f]}];
.tst.assert_throws["solve_tri non-square throws";{.la.solve_tri[(1 2 3f;0 4 5f);1 2f]}];
.tst.assert_throws["solve_tri length mismatch throws";{.la.solve_tri[(1 2f;0 3f);1 2 3f]}];
.tst.assert_throws["solve_tri 2D row mismatch throws";{.la.solve_tri[(1 2f;0 3f);(1 2f;3 4f;5 6f)]}];
.tst.assert_throws["solve_tri non-finite b throws";{.la.solve_tri[(1 2f;0 3f);1 0n]}];
.tst.assert_throws["solve_tri m x 0 2D b throws";{.la.solve_tri[.la.eye 2;(();())]}];
.tst.assert_throws["solve_tri 0W in 1D b throws";{.la.solve_tri[.la.eye 2;1 0W]}];

/=============================================================================
/ 4. .la.chol and .la.logdet edge cases & validation
/=============================================================================
-1 "\nTesting .la.chol and .la.logdet edge cases:";
.tst.assert_approx["chol 1x1";.la.chol enlist enlist 9f;enlist enlist 3f;1e-14];
.tst.assert_approx["logdet 1x1";.la.logdet enlist enlist 9f;log 9f;1e-14];
.tst.assert_approx["logdet huge SPD (no det overflow)";.la.logdet .la.diag_matrix 1e200 1e200 1e200f;600f*log 10f;1e-10];
.tst.assert_approx["logdet tiny SPD (no det underflow)";.la.logdet .la.diag_matrix 1e-200 1e-200 1e-200f;-600f*log 10f;1e-10];
A_spd_big:(2e200 1e200;1e200 2e200);
L_spd_big:.la.chol A_spd_big;
.tst.assert_approx["chol 1e200 non-diag SPD L L'=A scaled";(L_spd_big%1e100) mmu flip L_spd_big%1e100;A_spd_big%1e200;1e-14];
A_spd_tiny:(2e-200 1e-200;1e-200 2e-200);
L_spd_tiny:.la.chol A_spd_tiny;
.tst.assert_approx["chol 1e-200 non-diag SPD L L'=A scaled";(L_spd_tiny%1e-100) mmu flip L_spd_tiny%1e-100;A_spd_tiny%1e-200;1e-14];
A_c_hi:(1e308 0.5e308;0.5e308 1e308);
L_c_hi:.la.chol A_c_hi;
.tst.assert_approx["chol 1e308 L L'=A scaled";(L_c_hi%1e154) mmu flip L_c_hi%1e154;A_c_hi%1e308;1e-14];
.tst.assert_approx["logdet 1e308";.la.logdet A_c_hi;(2f*log 1e308)+log 0.75;1e-12];
A_c_sub:(2e-320 1e-320;1e-320 2e-320);
L_c_sub:.la.chol A_c_sub;
.tst.assert_approx["chol 1e-320 L L'=A scaled";(L_c_sub%sqrt 1e-320) mmu flip L_c_sub%sqrt 1e-320;A_c_sub%1e-320;1e-14];
.tst.assert_approx["logdet 1e-320";.la.logdet A_c_sub;(2f*log 1e-320)+log 3f;1e-12];
if[0f<5e-324;
  A_chol_sub:(1f,1e-170*1f+1e-12;1e-170,5e-324);
  L_chol_sub:.la.chol A_chol_sub;
  .tst.assert["chol asymmetric subnormal 5e-324 diag finite";not any (null raze L_chol_sub) or 0w=abs raze L_chol_sub];
  .tst.assert_approx["chol asymmetric subnormal 5e-324 L[0;0]=1";L_chol_sub[0;0];1f;1e-14];
  .tst.assert_approx["chol asymmetric subnormal 5e-324 L[1;1]=sqrt(5e-324)";L_chol_sub[1;1]%sqrt 5e-324;1f;1e-12];
  .tst.assert_approx["chol asymmetric subnormal 5e-324 L[1;0]=1e-170";L_chol_sub[1;0]%1e-170;1f;1e-10];
  .tst.assert_equal["chol asymmetric subnormal 5e-324 L[0;1]=0";L_chol_sub[0;1];0f]];
.tst.assert_throws["chol symmetrizes 1e-14 asymm (not PD)";{.la.chol ((1f;1f-1e-14);(1f+3e-14;1f))}];
.tst.assert_throws["chol asymmetric throws";{.la.chol (1 100f;0 1f)}];
.tst.assert_throws["logdet asymmetric throws";{.la.logdet (1 100f;0 1f)}];
.tst.assert_throws["chol pairwise asymmetric large diag throws";{.la.chol (1e15 0 0f;0 1 1f;0 0 1f)}];
.tst.assert_throws["chol exact singular (9 21;21 49) throws";{.la.chol (9 21f;21 49f)}];
.tst.assert_throws["chol exact singular (361 19;19 1) throws";{.la.chol (361 19f;19 1f)}];
.tst.assert_throws["logdet exact singular (9 21;21 49) throws";{.la.logdet (9 21f;21 49f)}];
.tst.assert_approx["logdet extreme diag SPD (1e200,1e-200)";.la.logdet (1e200 0.5;0.5 1e-200);log 0.75;1e-12];
.tst.assert_throws["chol non-PD zero diag throws";{.la.chol (0 0f;0 1f)}];
.tst.assert_equal["chol zero matrix msg";.tst._throws_msg {.la.chol (0 0f;0 0f)};"invalid_arg: matrix is not positive definite"];
.tst.assert_throws["chol non-PD indefinite throws";{.la.chol (1 2f;2 1f)}];
.tst.assert_throws["chol non-PD negative throws";{.la.chol (-1 0f;0 -1f)}];
.tst.assert_throws["chol singular PSD throws";{.la.chol (1 1f;1 1f)}];
.tst.assert_throws["chol rectangular throws";{.la.chol (1 0 0f;0 1 0f)}];
.tst.assert_throws["chol empty throws";{.la.chol ()}];
.tst.assert_throws["chol non-finite throws";{.la.chol (1 0n;0n 1f)}];
.tst.assert_throws["logdet non-PD throws";{.la.logdet (1 2f;2 1f)}];

/=============================================================================
/ 5. .la.eigh edge cases & validation
/=============================================================================
-1 "\nTesting .la.eigh edge cases:";
eh1:.la.eigh enlist enlist -5f;
.tst.assert_equal["eigh 1x1 values";eh1`values;enlist -5f];
.tst.assert_equal["eigh 1x1 vectors";eh1`vectors;enlist enlist 1f];
ehd:.la.eigh (5 0 0f;0 -2 0f;0 0 3f);
.tst.assert_equal["eigh diag ascending values";ehd`values;-2 3 5f];
.tst.assert_approx["eigh diag V D V'=A";(ehd[`vectors] mmu .la.diag_matrix ehd`values) mmu flip ehd`vectors;(5 0 0f;0 -2 0f;0 0 3f);1e-14];
ehz:.la.eigh (0 0f;0 0f);
.tst.assert_equal["eigh zero 2x2 values";ehz`values;0 0f];
.tst.assert_approx["eigh zero 2x2 V'V=I";(flip ehz`vectors) mmu ehz`vectors;.la.eye 2;1e-14];
.tst.assert_throws["eigh asymmetric throws";{.la.eigh (1 5f;0 2f)}];
.tst.assert_throws["eigh pairwise asymmetric large diag throws";{.la.eigh (1e15 0 0f;0 1 100f;0 0 1f)}];
eh_gr1:.la.eigh (1e15 0 0f;0 1 2f;0 2 1f);
.tst.assert_approx["eigh graded block finds negative eig";eh_gr1`values;-1 3 1e15;1e-10];
eh_gr2:.la.eigh (1 0 0f;(0f;1e-13;5e-13);(0f;5e-13;2e-13));
.tst.assert_approx["eigh small graded block exact signs";eh_gr2`values;((1.5e-13-0.5e-13*sqrt 101f);(1.5e-13+0.5e-13*sqrt 101f);1f);1e-24];
A_gr3:(10 0 0f;(0f;1f;5e-12);(0f;5e-12;1f+1e-12));
eh_gr3:.la.eigh A_gr3;
.tst.assert_approx["eigh graded block eigenvectors V'AV=D";((flip eh_gr3`vectors) mmu A_gr3 mmu eh_gr3`vectors)-.la.diag_matrix eh_gr3`values;3#enlist 3#0f;1e-14];
.tst.assert_equal["eigen_jacobi returns ascending values";.la.eigen_jacobi (5 0f;0 -2f);-2 5f];
.tst.assert_throws["eigh rectangular throws";{.la.eigh (1 2 3f;4 5 6f)}];
.tst.assert_throws["eigh empty throws";{.la.eigh ()}];
.tst.assert_throws["eigh non-finite throws";{.la.eigh (1 0n;0n 1f)}];

/=============================================================================
/ 6. .la.svd, .la.lstsq, .la.lstsq_rcond, .la.pinv, .la.rank edge cases
/=============================================================================
-1 "\nTesting .la.svd / lstsq / pinv / rank edge cases:";

/ Zero matrix SVD: no 0n in U/V, orthonormal U/V, rank=0, x=0, pinv=0
Z32:(0 0f;0 0f;0 0f);
sz:.la.svd Z32;
.tst.assert["svd zero 3x2 no nulls";(not any null raze sz`u) and (not any null sz`s) and not any null raze sz`v];
.tst.assert_equal["svd zero 3x2 s=0";sz`s;0 0f];
.tst.assert_approx["svd zero 3x2 U'U=I";(flip sz`u) mmu sz`u;.la.eye 2;1e-14];
.tst.assert_approx["svd zero 3x2 V'V=I";(flip sz`v) mmu sz`v;.la.eye 2;1e-14];
.tst.assert_equal["rank zero 3x2 = 0";.la.rank Z32;0];
lsz:.la.lstsq[Z32;1 2 3f];
.tst.assert_equal["lstsq zero 3x2 rank=0";lsz`rank;0];
.tst.assert_equal["lstsq zero 3x2 x=0 0f";lsz`x;0 0f];
.tst.assert_equal["pinv zero 3x2 = zero 2x3";.la.pinv Z32;(0 0 0f;0 0 0f)];

/ Exact rank-deficient with zero column & wide zero matrix
Zw:(0 0 0f;0 0 0f);
szw:.la.svd Zw;
.tst.assert["svd wide zero 2x3 no nulls & finite";(not any (null raze szw`u) or 0w=abs raze szw`u) and (not any (null szw`s) or 0w=abs szw`s) and not any (null raze szw`v) or 0w=abs raze szw`v];
.tst.assert_approx["svd wide zero 2x3 U'U=I";(flip szw`u) mmu szw`u;.la.eye 2;1e-14];
.tst.assert_approx["svd wide zero 2x3 V'V=I";(flip szw`v) mmu szw`v;.la.eye 2;1e-14];

/ 1x1, 1x3, 3x1 SVD
s11:.la.svd enlist enlist -7f;
.tst.assert_approx["svd 1x1 s=7";s11`s;enlist 7f;1e-14];
.tst.assert_approx["svd 1x1 recon";((s11`u) mmu .la.diag_matrix s11`s) mmu flip s11`v;enlist enlist -7f;1e-14];
s13:.la.svd enlist 3 4 0f;
.tst.assert_approx["svd 1x3 s=5";s13`s;enlist 5f;1e-14];
.tst.assert_approx["svd 1x3 recon";((s13`u) mmu .la.diag_matrix s13`s) mmu flip s13`v;enlist 3 4 0f;1e-14];
s31:.la.svd (enlist 3f;enlist 4f;enlist 0f);
.tst.assert_approx["svd 3x1 s=5";s31`s;enlist 5f;1e-14];
.tst.assert_approx["svd 3x1 recon";((s31`u) mmu .la.diag_matrix s31`s) mmu flip s31`v;(enlist 3f;enlist 4f;enlist 0f);1e-14];

/ Extreme scale SVD (no overflow/underflow)
Abig:(2e160 1e160;1e160 2e160);
sbig:.la.svd Abig;
.tst.assert_approx["svd 1e160 scale s rel_err";(abs (sbig`s)-3e160 1e160)%3e160 1e160;0 0f;1e-12];
Atiny:(2e-160 1e-160;1e-160 2e-160);
stiny:.la.svd Atiny;
.tst.assert_approx["svd 1e-160 scale s rel_err";(abs (stiny`s)-3e-160 1e-160)%3e-160 1e-160;0 0f;1e-12];

/ High-dynamic-range SVD (ratio-safe rotation avoids r2/tau overflow)
A_hdr1:(1e160 6e-150;0f,8e-150);
s_hdr1:.la.svd A_hdr1;
.tst.assert_approx["svd HDR1 s rel_err";(abs (s_hdr1`s)-1e160 8e-150)%1e160 8e-150;0 0f;1e-12];
.tst.assert_approx["svd HDR1 U'U=I";(flip s_hdr1`u) mmu s_hdr1`u;.la.eye 2;1e-14];
.tst.assert_approx["svd HDR1 V'V=I";(flip s_hdr1`v) mmu s_hdr1`v;.la.eye 2;1e-14];
A_hdr2:(20f,3e-308;0f,1e-300);
s_hdr2:.la.svd A_hdr2;
.tst.assert_approx["svd HDR2 s rel_err";(abs (s_hdr2`s)-20f,1e-300)%20f,1e-300;0 0f;1e-12];
.tst.assert_approx["svd HDR2 U'U=I";(flip s_hdr2`u) mmu s_hdr2`u;.la.eye 2;1e-14];
.tst.assert_approx["svd HDR2 V'V=I";(flip s_hdr2`v) mmu s_hdr2`v;.la.eye 2;1e-14];

/ 40x40 orthogonal and rank-1 SVD (scaled tol + vectorized Ur completion)
Q40:(.la.qr 40 40#sin 1f+til 1600)`q;
sQ40:.la.svd Q40;
.tst.assert_approx["svd 40x40 orthogonal s=1";sQ40`s;40#1f;1e-12];
.tst.assert_approx["svd 40x40 orthogonal U'U=I";(flip sQ40`u) mmu sQ40`u;.la.eye 40;1e-12];
.tst.assert_approx["svd 40x40 orthogonal recon";((sQ40`u) mmu .la.diag_matrix sQ40`s) mmu flip sQ40`v;Q40;1e-12];
A_r1_40:.la.outer[40#1f;1f+til 40];
sr1_40:.la.svd A_r1_40;
sv1_40:sqrt 40f*sum (1f+til 40)*1f+til 40;
.tst.assert_approx["svd 40x40 rank-1 top sv";first sr1_40`s;sv1_40;1e-10];
.tst.assert_approx["svd 40x40 rank-1 U'U=I";(flip sr1_40`u) mmu sr1_40`u;.la.eye 40;1e-12];
.tst.assert_approx["svd 40x40 rank-1 V'V=I";(flip sr1_40`v) mmu sr1_40`v;.la.eye 40;1e-12];
.tst.assert_approx["svd 40x40 rank-1 recon";(((sr1_40`u) mmu .la.diag_matrix sr1_40`s) mmu flip sr1_40`v)%sv1_40;A_r1_40%sv1_40;1e-12];
.tst.assert["svd 40x40 rank-1 trailing sv small";all (1_sr1_40`s)<=1e-13*sv1_40];

/ Graded 3x3 singular subspace (tests per-column Demmel-Veselic noise floor)
A_grad:(1 0 0f;0f,6e-20,8e-20;0f,0f,6e-20);
s_grad:.la.svd A_grad;
grad_sv_exp:1f,1.121110255092798e-19,3.211102550927979e-20;
.tst.assert_approx["svd graded 3x3 sv rel_err";(abs (s_grad`s)-grad_sv_exp)%grad_sv_exp;0 0 0f;1e-12];
.tst.assert_approx["svd graded 3x3 recon scaled";((((s_grad`u) mmu .la.diag_matrix s_grad`s) mmu flip s_grad`v)[1 2;1 2])%1e-20;A_grad[1 2;1 2]%1e-20;1e-12];
ls_grad:.la.lstsq_rcond[A_grad;1f,1.4e-19,6e-20;1e-25];
.tst.assert_equal["lstsq_rcond graded 3x3 rank=3";ls_grad`rank;3];
.tst.assert_approx["lstsq_rcond graded 3x3 x=1 1 1";ls_grad`x;1 1 1f;1e-12];

/ Coupled tiny 3x3 sub-threshold rows
A_nf:(1 0 0f;0 1e-17 1e-17;0 1e-17 2e-17);
snf:.la.svd A_nf;
.tst.assert_approx["svd coupled tiny 3x3 U'U=I";(flip snf`u) mmu snf`u;.la.eye 3;1e-14];
.tst.assert_approx["svd coupled tiny 3x3 V'V=I";(flip snf`v) mmu snf`v;.la.eye 3;1e-14];
.tst.assert_approx["svd coupled tiny 3x3 recon";((snf`u) mmu .la.diag_matrix snf`s) mmu flip snf`v;A_nf;1e-15];

/ n=1 and m=1 SVD at near-DBL_MAX and subnormal floor
s41_hi:.la.svd 4#enlist enlist 1e308;
.tst.assert_approx["svd 4x1 1e308 U'U=I";(flip s41_hi`u) mmu s41_hi`u;enlist enlist 1f;1e-14];
s14_hi:.la.svd enlist 4#1e308;
.tst.assert_approx["svd 1x4 1e308 V'V=I";(flip s14_hi`v) mmu s14_hi`v;enlist enlist 1f;1e-14];
s21_sub:.la.svd 2#enlist enlist xexp[2f;-1074];
.tst.assert_approx["svd 2x1 subnormal U'U=I";(flip s21_sub`u) mmu s21_sub`u;enlist enlist 1f;1e-14];
s12_sub:.la.svd enlist 2#xexp[2f;-1074];
.tst.assert_approx["svd 1x2 subnormal V'V=I";(flip s12_sub`v) mmu s12_sub`v;enlist enlist 1f;1e-14];

/ Unscaled _svd_raw consumers near DBL_MAX and DBL_MIN
H4_hi:1e308*(1 1 1 1f;1 1 -1 -1f;1 -1 1 -1f;1 -1 -1 1f);
.tst.assert_approx["cond 1e308 Hadamard 4x4 = 1";.la.cond H4_hi;1f;1e-12];
.tst.assert_equal["rank 1e308 Hadamard 4x4 = 4";.la.rank H4_hi;4];
ls_h4:.la.lstsq[H4_hi;4#1e308];
.tst.assert_equal["lstsq 1e308 Hadamard rank=4";ls_h4`rank;4];
.tst.assert_approx["lstsq 1e308 Hadamard x=1 0 0 0";ls_h4`x;1 0 0 0f;1e-12];
.tst.assert_approx["pinv 1e308 Hadamard A*A+=I";H4_hi mmu .la.pinv H4_hi;.la.eye 4;1e-12];
A42_hi:(1e308 0f;1e308 0f;1e308 1e307;1e308 -1e307);
.tst.assert_equal["rank 1e308 A42 = 2";.la.rank A42_hi;2];
ls_a42:.la.lstsq[A42_hi;4#1e308];
.tst.assert_equal["lstsq 1e308 A42 rank=2";ls_a42`rank;2];
.tst.assert_approx["lstsq 1e308 A42 x=1 0";ls_a42`x;1 0f;1e-12];
u_sub:xexp[2f;-1074];
A_sub_u:((u_sub;u_sub);(u_sub;2f*u_sub));
.tst.assert_equal["rank subnormal (u,u;u,2u) = 2";.la.rank A_sub_u;2];
.tst.assert_approx["cond subnormal (u,u;u,2u)";.la.cond A_sub_u;(3f+sqrt 5f)%3f-sqrt 5f;1e-12];
A_sub_c:(1e-310 1e-310;1e-310 1.0000000001e-310);
.tst.assert_equal["rank subnormal 1e-310 cond~4e10 = 2";.la.rank A_sub_c;2];
.tst.assert_approx["cond subnormal 1e-310 cond~4e10 rel_err";(abs (.la.cond A_sub_c)-4e10)%4e10;0f;1e-3];
if[0f<5e-324;
  s_sub_j:(.la.svd (1 0 0f;0 1e-318 1e-318;0 1e-318 2e-318))`s;
  .tst.assert_approx["svd subnormal 1e-318 Jacobi converges";s_sub_j%1f,1e-318,1e-318;1f,(0.5*3f+sqrt 5f),0.5*3f-sqrt 5f;1e-4];
  s_sub_def:(.la.svd (5e-324 0.6;0 0.8f))`s;
  .tst.assert_approx["svd mixed subnormal deflation converges s[0]=1";first s_sub_def;1f;1e-14];
  .tst.assert_equal["svd mixed subnormal deflation s[1]=5e-324";last s_sub_def;5e-324];
  s_sub_qr0:(.la.svd (5e-324 6e-21;0 8e-21))`s;
  .tst.assert_approx["svd mixed subnormal small-qr0 converges s[0]=1e-20";(first s_sub_qr0)%1e-20;1f;1e-14];
  .tst.assert_equal["svd mixed subnormal small-qr0 s[1]=5e-324";last s_sub_qr0;5e-324];
  s_sub_jac:(.la.svd (5e-324 6e-181;0 8e-181))`s;
  .tst.assert_approx["svd mixed subnormal jacobi_cs converges s[0]=1e-180";(first s_sub_jac)%1e-180;1f;1e-14];
  .tst.assert_equal["svd mixed subnormal jacobi_cs s[1]=5e-324";last s_sub_jac;5e-324];
  H4_ls:(1 1 1 1f;1 -1 1 -1f;1 1 -1 -1f;1 -1 -1 1f);
  .tst.assert_approx["lstsq subnormal RHS b upscaled";(.la.lstsq[5e-324*H4_ls;5e-324 0 0 0f])`x;0.25 0.25 0.25 0.25f;1e-12];
  A_wy:1e290*0.5*(1 1 1 1f;1 1 -1 -1f);
  x_wy:(.la.lstsq[A_wy;(1e290*5e-324)*1 1f])`x;
  .tst.assert_equal["lstsq subnormal y vk*y upscaled";2#x_wy;2#5e-324]];

/ lstsq_rcond 2D RHS: rank=0, rank=1, and m x 1 shape preservation
ls_z2d:.la.lstsq_rcond[Z32;(1 2f;3 4f;5 6f);0n];
.tst.assert_equal["lstsq_rcond zero 2D rank=0";ls_z2d`rank;0];
.tst.assert_equal["lstsq_rcond zero 2D x shape 2x2";ls_z2d`x;(0 0f;0 0f)];
ls_r1_2d:.la.lstsq_rcond[(1 0f;0 1e-12;0 0f);(2 6f;3 9f;4 12f);1e-10];
.tst.assert_equal["lstsq_rcond rank=1 2D rank";ls_r1_2d`rank;1];
.tst.assert_approx["lstsq_rcond rank=1 2D x";ls_r1_2d`x;(2 6f;0 0f);1e-14];
ls_m1:.la.lstsq_rcond[(1 0f;0 2f;0 0f);(enlist 3f;enlist 8f;enlist 5f);0n];
.tst.assert["lstsq_rcond m x 1 returns 2D n x 1";(0h=type ls_m1`x) and (2=count ls_m1`x) and all 1=count each ls_m1`x];
.tst.assert_approx["lstsq_rcond m x 1 values";raze ls_m1`x;3 4f;1e-14];
.tst.assert_equal["lstsq zero 1D b returns 0";(.la.lstsq[.la.eye 2;0 0f])`x;0 0f];
.tst.assert_equal["lstsq zero 2D b returns 0";(.la.lstsq[.la.eye 2;(0 0f;0 0f)])`x;(0 0f;0 0f)];
.tst.assert_equal["lstsq_rcond rcond=0f retains tiny sv";(.la.lstsq_rcond[(1 0f;0 1e-20);1 1e-20f;0f])`rank;2];
.tst.assert_equal["lstsq_rcond rcond=1f truncates all sv";(.la.lstsq_rcond[.la.eye 2;3 4f;1f])`rank`x;(0;0 0f)];
ls_ovf:.la.lstsq[(1e-200 0f;0f,1e-200;0 0f);1e-50 1e-50 1e150f];
.tst.assert_approx["lstsq bm%sc overflow fallback";(ls_ovf`x)%1e150;1 1f;1e-12];

/ Phase 3 numerical edge cases: Jacobi efloor, RHS scaling, fuzzy cutoff, extreme cols, cond perm
A_p3c1:(1 1 1f;0 1.7e-15 1.7e-15;0 0 1.7e-15);
ls_p3c1:.la.lstsq[A_p3c1;0 0 1.7e-15];
.tst.assert_equal["lstsq Jacobi small-block rank=2";ls_p3c1`rank;2];
.tst.assert_approx["lstsq Jacobi small-block x";ls_p3c1`x;-0.5 0 0.5f;1e-10];
.tst.assert_approx["lstsq orthogonal huge residual";(.la.lstsq[enlist each 1e-200 0f;1e-200 1e200])`x;enlist 1f;1e-12];
.tst.assert_approx["lstsq wide-dynamic-range RHS";((.la.lstsq[.la.eye 2;1e200 1e-200])`x)%1e200 1e-200;1 1f;1e-12];
.tst.assert_approx["lstsq_rcond subnormal sk rcond=0";(.la.lstsq_rcond[(1 0f;0f,1e-315);0f,1e-315;0f])`x;0 1f;1e-12];
.tst.assert_approx["lstsq_rcond underflow bm%sc";((.la.lstsq_rcond[(1e308 0f;0 1e200);0 1e-20;0f])`x)%1f,1e-220;0 1f;1e-12];
.tst.assert_approx["lstsq_rcond underflow bm%sc 1e175";((.la.lstsq_rcond[(1e175 0f;0f,1e145);0f,1e-150;1e-35])`x)%1f,1e-295;0 1f;1e-12];
.tst.assert_equal["lstsq_rcond strict cutoff near 1";(.la.lstsq_rcond[.la.eye 2;1 2f;0.9999999999999999])`rank;2];
.tst.assert_equal["lstsq_rcond strict cutoff near 1e-15";(.la.lstsq_rcond[(1 0f;0 1.000000000000001e-15);1 1f;1e-15])`rank;2];
.tst.assert_approx["svd diag(1e200,1e-200) s";((.la.svd A_excol)`s)%1e200 1e-200;1 1f;1e-12];
.tst.assert_equal["lstsq_rcond diag(1e200,1e-200) rcond=0 rank=2";(.la.lstsq_rcond[A_excol;1e200 1e-200;0f])`rank;2];
.tst.assert_approx["cond permuted diag(1,1e-20) invariant";(.la.cond (0 1f;1e-20 0f))%1e20;1f;1e-12];
.tst.assert_approx["cond permuted diag(1,3e-16) invariant";(.la.cond (0f,3e-16;1 0f))*3e-16;1f;1e-12];

/ Tiny rank-1 matrices (underflow-safe effective rank & pinv projection)
A_sub1:(1e-309 3e-309;2e-309 6e-309);
.tst.assert_equal["rank tiny 1e-309 rank-1 = 1";.la.rank A_sub1;1];
pinv_sub1:.la.pinv A_sub1;
.tst.assert_approx["pinv tiny 1e-309 A*A+";A_sub1 mmu pinv_sub1;(0.2 0.4f;0.4 0.8f);1e-12];
A_sub2:(1e-308 3e-308;2e-308 6e-308);
.tst.assert_equal["rank tiny 1e-308 rank-1 = 1";.la.rank A_sub2;1];
pinv_sub2:.la.pinv A_sub2;
.tst.assert_approx["pinv tiny 1e-308 A*A+";A_sub2 mmu pinv_sub2;(0.2 0.4f;0.4 0.8f);1e-12];

/ .la.cond via .la.svd on ill-conditioned & below-cutoff matrices
.tst.assert_approx["cond upper-tri kappa=2e15 rel_err";(abs (.la.cond (1 1f;0f,1e-15))-2e15)%2e15;0f;1e-12];
s_rot2:sqrt 0.5;
Q_rot2:((s_rot2;neg s_rot2);(s_rot2;s_rot2));
A_k15:(Q_rot2 mmu .la.diag_matrix 1 1e-15f) mmu flip Q_rot2;
.tst.assert_approx["cond rotated kappa=1e15 finite rel_err";(abs (.la.cond A_k15)-1e15)%1e15;0f;5e-2];
.tst.assert_equal["cond non-diag below n*eps cutoff = 0w";.la.cond (Q_rot2 mmu .la.diag_matrix 1 2e-16f) mmu flip Q_rot2;0w];

/ .la._check_rhs error messages name R / L
.tst.assert_equal["solve_tri mismatch names R";.tst._throws_msg {.la.solve_tri[(1 2f;0 3f);1 2 3f]};"invalid_arg: b length must match rows of R"];
.tst.assert_equal["solve_tri_lower mismatch names L";.tst._throws_msg {.la.solve_tri_lower[(1 0f;2 3f);1 2 3f]};"invalid_arg: b length must match rows of L"];

/ Moore-Penrose 4 axioms on rank-deficient rectangular matrix
Amp:(1 2 3f;2 4 6f;1 0 1f;0 2 2f);
Ap:.la.pinv Amp;
.tst.assert_approx["pinv axiom 1: A A+ A = A";(Amp mmu Ap) mmu Amp;Amp;1e-12];
.tst.assert_approx["pinv axiom 2: A+ A A+ = A+";(Ap mmu Amp) mmu Ap;Ap;1e-12];
.tst.assert_approx["pinv axiom 3: (A A+)' = A A+";Amp mmu Ap;flip Amp mmu Ap;1e-12];
.tst.assert_approx["pinv axiom 4: (A+ A)' = A+ A";Ap mmu Amp;flip Ap mmu Amp;1e-12];

/ Validation for svd / lstsq / lstsq_rcond / pinv / rank
.tst.assert_throws["svd empty throws";{.la.svd ()}];
.tst.assert_throws["svd 1D throws";{.la.svd 1 2 3f}];
.tst.assert_throws["svd non-finite throws";{.la.svd (1 0w;0 1f)}];
.tst.assert_throws["rank empty throws";{.la.rank ()}];
.tst.assert_throws["pinv empty throws";{.la.pinv ()}];
.tst.assert_throws["lstsq row mismatch throws";{.la.lstsq[(1 2f;3 4f);1 2 3f]}];
.tst.assert_throws["lstsq non-finite b throws";{.la.lstsq[(1 2f;3 4f);1 0n]}];
.tst.assert_throws["lstsq 0Wh in 2D b throws";{.la.lstsq[.la.eye 2;(1 2h;3 0Wh)]}];
.tst.assert_throws["lstsq_rcond negative rcond throws";{.la.lstsq_rcond[(1 0f;0 1f);1 2f;-1e-10]}];
.tst.assert_throws["lstsq_rcond inf rcond throws";{.la.lstsq_rcond[(1 0f;0 1f);1 2f;0w]}];
.tst.assert_throws["lstsq_rcond 0W rcond throws";{.la.lstsq_rcond[.la.eye 2;1 2f;0W]}];
.tst.assert_throws["lstsq_rcond 0N int null throws";{.la.lstsq_rcond[.la.eye 2;1 2f;0N]}];
.tst.assert_throws["lstsq_rcond 0Ni int null throws";{.la.lstsq_rcond[.la.eye 2;1 2f;0Ni]}];
.tst.assert_throws["lstsq_rcond 0Ne real null throws";{.la.lstsq_rcond[.la.eye 2;1 2f;0Ne]}];
.tst.assert_throws["lstsq_rcond vector rcond throws";{.la.lstsq_rcond[(1 0f;0 1f);1 2f;1e-15 1e-15]}];
.tst.assert_throws["lstsq_rcond symbol rcond throws";{.la.lstsq_rcond[(1 0f;0 1f);1 2f;`auto]}];
