/ test_la_tools.q — Unit & validation tests for Wave 2: statsmodels tools.linalg & tools.tools

-1 "\n--- Wave 2: LA Tools Unit & Validation Tests ---";

/=============================================================================
/ 1. .la.logdet_symm edge cases & validation
/=============================================================================
-1 "\nTesting .la.logdet_symm unit & validation:";
.tst.assert_approx["logdet_symm 1x1";.la.logdet_symm[enlist enlist 4f;()!()];log 4f;1e-14];
ld_int:.la.logdet_symm[(2 1;1 2);()!()];
.tst.assert_equal["logdet_symm int matrix type -9h";type ld_int;-9h];
.tst.assert_approx["logdet_symm int matrix";ld_int;log 3f;1e-14];
.tst.assert_approx["logdet_symm matches logdet";.la.logdet_symm[(4 1f;1 3f);()!()];.la.logdet (4 1f;1 3f);1e-15];
.tst.assert_approx["logdet_symm nontrivial symm (2 1.1;0.9 2)";.la.logdet_symm[(2 1.1f;0.9 2f);`check_symm`tol!(1b;0.2)];log 3f;1e-14];

/ Symmetry check with tight and loose tol
A_slight:(2f,1f+1e-11;1f,2f);
.tst.assert_throws["logdet_symm check_symm=1b tol=0 rejects 1e-11 asymmetry";{.la.logdet_symm[A_slight;`check_symm`tol!(1b;0f)]}];
.tst.assert_throws["logdet_symm check_symm=1b tol=1e-12 rejects 1e-11 asymmetry";{.la.logdet_symm[A_slight;`check_symm`tol!(1b;1e-12)]}];
.tst.assert_approx["logdet_symm check_symm=1b tol=1e-10 accepts 1e-11 asymmetry";.la.logdet_symm[A_slight;`check_symm`tol!(1b;1e-10)];log 3f;1e-9];
A_mod:(2f,1f+1e-8;1f,2f);
.tst.assert_approx["logdet_symm check_symm=0b accepts A_mod (lower tri)";.la.logdet_symm[A_mod;()!()];log 3f;1e-14];
.tst.assert_approx["logdet_symm check_symm=1b tol=1e-6 accepts 1e-8 asymmetry";.la.logdet_symm[A_mod;`check_symm`tol!(1b;1e-6)];log 3f;1e-6];
.tst.assert_throws["logdet_symm check_symm=1b default tol rejects 1e-8 asymmetry";{.la.logdet_symm[A_mod;enlist[`check_symm]!enlist 1b]}];

/ Monotonicity & scale-relative symmetry check (check_symm=0b uses lower triangle; check_symm=1b is scale-invariant)
.tst.assert_approx["logdet_symm check_symm=0b asymmetric upper uses lower tri";.la.logdet_symm[(2 5f;0 2f);()!()];log 4f;1e-14];
.tst.assert_approx["logdet_symm check_symm=0b tiny asymmetric upper uses lower tri";.la.logdet_symm[1e-12*(4 3f;0 4f);()!()];2f*log 4e-12;1e-12];
.tst.assert_throws["logdet_symm check_symm=1b rejects tiny asymmetric";{.la.logdet_symm[1e-12*(4 3f;0 4f);enlist[`check_symm]!enlist 1b]}];
.tst.assert_approx["logdet_symm check_symm=1b accepts 1e12 14-digit symmetric";.la.logdet_symm[1e12*(4f,1f+1e-14;1f,4f);enlist[`check_symm]!enlist 1b];(log 15f)+2f*log 1e12;1e-12];
.tst.assert_approx["logdet_symm 5e307 check_symm=0b";.la.logdet_symm[5e307*(2 1f;1 2f);()!()];(log 3f)+2f*log 5e307;1e-11];
.tst.assert_approx["logdet_symm 5e307 check_symm=1b";.la.logdet_symm[5e307*(2 1f;1 2f);enlist[`check_symm]!enlist 1b];(log 3f)+2f*log 5e307;1e-11];
.tst.assert_approx["logdet_symm graded diag (1e200,1e-200) offdiag 1e-215 default";.la.logdet_symm[(1e200 1e-215;1e-215 1e-200);()!()];0f;1e-12];
.tst.assert_approx["logdet_symm graded diag (1e200,1e-200) offdiag 1e-215 check_symm=1b";.la.logdet_symm[(1e200 1e-215;1e-215 1e-200);enlist[`check_symm]!enlist 1b];0f;1e-12];
.tst.assert_approx["logdet_symm 3x3 asymmetric upper uses lower tri";.la.logdet_symm[(4 99 -77f;1 5 88f;2 3 6f);()!()];.la.logdet (4 1 2f;1 5 3f;2 3 6f);1e-14];
.tst.assert_throws["logdet_symm exact IEEE-754 tol boundary rejects";{.la.logdet_symm[(1f,0.25*1f+1e-14;0f,1f);`check_symm`tol!(1b;0.25)]}];
if[0f<5e-324;
  A_ld_sub:(1f,1e-170;0f,5e-324);
  .tst.assert_approx["logdet_symm subnormal diag 5e-324 check_symm=1b";.la.logdet_symm[A_ld_sub;enlist[`check_symm]!enlist 1b];log 5e-324;1e-10]];
.tst.assert_throws["logdet_symm tol=0 rejects (1e308,1e-20;0,1)";{.la.logdet_symm[(1e308 1e-20;0 1f);`check_symm`tol!(1b;0f)]}];
A_nsym:((1f;1f-1e-14);(1f+3e-14;1f));
.tst.assert_throws["logdet_symm check_symm=1b symmetrizes 1e-14 asymm (not PD)";{.la.logdet_symm[A_nsym;enlist[`check_symm]!enlist 1b]}];
B_nsym:(2f,1f+1e-14;1f,2f);
.tst.assert_equal["logdet_symm check_symm=1b transpose-invariant at 1e-14";(.la.logdet_symm[B_nsym;enlist[`check_symm]!enlist 1b])-.la.logdet_symm[flip B_nsym;enlist[`check_symm]!enlist 1b];0f];

/ Validation
.tst.assert_throws["logdet_symm non-PD throws";{.la.logdet_symm[(1 2f;2 1f);()!()]}];
.tst.assert_throws["logdet_symm asymmetric throws";{.la.logdet_symm[(2 5f;0 2f);enlist[`check_symm]!enlist 1b]}];
.tst.assert_throws["logdet_symm non-square throws";{.la.logdet_symm[(1 2 3f;4 5 6f);()!()]}];
.tst.assert_throws["logdet_symm empty throws";{.la.logdet_symm[();()!()]}];
.tst.assert_throws["logdet_symm non-finite throws";{.la.logdet_symm[(1 0n;0n 1f);()!()]}];
.tst.assert_throws["logdet_symm non-dict opts throws";{.la.logdet_symm[(2 0f;0 2f);1b]}];
.tst.assert_throws["logdet_symm string opts throws";{.la.logdet_symm[(2 0f;0 2f);"bad"]}];
.tst.assert_throws["logdet_symm keyed table opts throws";{.la.logdet_symm[(2 0f;0 2f);([k:enlist `tol] v:enlist 1e-10)]}];
.tst.assert_throws["logdet_symm unknown opt throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`bogus]!enlist 1b]}];
.tst.assert_throws["logdet_symm non-bool check_symm throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`check_symm]!enlist 1]}];
.tst.assert_throws["logdet_symm bool-vec check_symm throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`check_symm]!enlist enlist 1b]}];
.tst.assert_throws["logdet_symm bool scalar tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist 1b]}];
.tst.assert_throws["logdet_symm negative tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist -1e-10]}];
.tst.assert_throws["logdet_symm null tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist 0n]}];
.tst.assert_throws["logdet_symm inf tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist 0w]}];
.tst.assert_throws["logdet_symm string tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist "1e-10"]}];
.tst.assert_equal["logdet_symm Z33 check_symm=1b exact msg";.tst._throws_msg {.la.logdet_symm[3#enlist 3#0f;enlist[`check_symm]!enlist 1b]};"invalid_arg: matrix is not positive definite"];

/=============================================================================
/ 2. .la.matrix_sqrt edge cases & validation
/=============================================================================
-1 "\nTesting .la.matrix_sqrt unit & validation:";
.tst.assert_approx["matrix_sqrt 1x1";.la.matrix_sqrt[enlist enlist 9f;()!()];enlist enlist 3f;1e-14];
.tst.assert_approx["matrix_sqrt 1x1 inverse";.la.matrix_sqrt[enlist enlist 4f;enlist[`inverse]!enlist 1b];enlist enlist 0.5;1e-14];
ms_int:.la.matrix_sqrt[(4 0;0 9);enlist[`full]!enlist 1b];
.tst.assert["matrix_sqrt int matrix float rows 9h";all 9h=type each ms_int];
.tst.assert_approx["matrix_sqrt int matrix full";ms_int;(2 0f;0 3f);1e-14];
.tst.assert_approx["matrix_sqrt asymmetric full=1b U*sqrt(S)*V'";.la.matrix_sqrt[(0 4f;9 0f);enlist[`full]!enlist 1b];(0 2f;3 0f);1e-14];

/ Rank-1 single-row shape (1 x n) when full=0b and n x n when full=1b
A_r1_sq:(1 2 1f;2 4 2f;1 2 1f);
R_r1:.la.matrix_sqrt[A_r1_sq;()!()];
.tst.assert_equal["matrix_sqrt rank-1 shape 1x3";.tst._shape R_r1;1 3];
.tst.assert_approx["matrix_sqrt rank-1 R'R=A";(flip R_r1) mmu R_r1;A_r1_sq;1e-12];
R_r1_f:.la.matrix_sqrt[A_r1_sq;enlist[`full]!enlist 1b];
.tst.assert_equal["matrix_sqrt rank-1 full shape 3x3";.tst._shape R_r1_f;3 3];
.tst.assert_approx["matrix_sqrt rank-1 full R'R=A";(flip R_r1_f) mmu R_r1_f;A_r1_sq;1e-12];

/ Empty mask cases (zero matrix and full-rank SPD with nullspace=1b)
Z33:3#enlist 3#0f;
.tst.assert_equal["matrix_sqrt zero full=0b empty";.la.matrix_sqrt[Z33;()!()];()];
.tst.assert_equal["matrix_sqrt zero full=1b zero 3x3";.la.matrix_sqrt[Z33;enlist[`full]!enlist 1b];Z33];
.tst.assert_equal["matrix_sqrt zero nullspace=1b full=0b zero 3x3";.la.matrix_sqrt[Z33;enlist[`nullspace]!enlist 1b];Z33];
.tst.assert_equal["matrix_sqrt zero nullspace=1b thr=0 empty";.la.matrix_sqrt[Z33;`nullspace`threshold!(1b;0f)];()];
.tst.assert_equal["matrix_sqrt zero nullspace=1b inv=1b thr=0 empty";.la.matrix_sqrt[Z33;`nullspace`inverse`threshold!(1b;1b;0f)];()];
.tst.assert_equal["matrix_sqrt SPD nullspace=1b full=0b empty";.la.matrix_sqrt[.la.eye 3;enlist[`nullspace]!enlist 1b];()];
.tst.assert_equal["matrix_sqrt SPD nullspace=1b full=1b zero 3x3";.la.matrix_sqrt[.la.eye 3;`nullspace`full!(1b;1b)];Z33];

/ threshold=0f retains tiny positive singular values
R_thr0:.la.matrix_sqrt[(1 0f;0 1e-20);enlist[`threshold]!enlist 0f];
.tst.assert_equal["matrix_sqrt threshold=0 retains 1e-20";.tst._shape R_thr0;2 2];
.tst.assert_approx["matrix_sqrt threshold=0 R'R=A";(flip R_thr0) mmu R_thr0;(1 0f;0 1e-20);1e-15];

/ Exact IEEE-754 threshold boundary (must not use q's 2^-43 tolerant comparison)
.tst.assert_equal["matrix_sqrt default threshold=1e-15";count .la.matrix_sqrt[.la.diag_matrix 1 2e-15 5e-16;()!()];2];
R_fz_hi:.la.matrix_sqrt[(1f,0f;0f,1f+1e-14);enlist[`threshold]!enlist 1f];
.tst.assert_equal["matrix_sqrt fuzzy boundary retains 1+1e-14 only";.tst._shape R_fz_hi;1 2];
R_fz_lo:.la.matrix_sqrt[(1f,0f;0f,1f-1e-14);`nullspace`threshold!(1b;1f)];
.tst.assert_equal["matrix_sqrt fuzzy boundary nullspace retains 1-1e-14 only";.tst._shape R_fz_lo;1 2];
.tst.assert_equal["matrix_sqrt 1x1 1+1e-14 thr=1 shape 1x1";.tst._shape .la.matrix_sqrt[enlist enlist 1f+1e-14;enlist[`threshold]!enlist 1f];1 1];
.tst.assert_equal["matrix_sqrt 1x1 1-1e-14 nullspace thr=1 shape 1x1";.tst._shape .la.matrix_sqrt[enlist enlist 1f-1e-14;`nullspace`threshold!(1b;1f)];1 1];
.tst.assert_equal["_cmp_scaled normal sc<1 exact eq sqrt(3)*1e-300";.la._cmp_scaled[sqrt 3f;1e-300;(sqrt 3f)*1e-300];0];
.tst.assert_equal["matrix_sqrt 1e-300 exact threshold excluded from nullspace";count .la.matrix_sqrt[1e-300*(1 0 0f;1 0 0f;1 0 0f);`nullspace`threshold!(1b;(sqrt 3f)*1e-300)];2];

/ Extreme 1e308 / 3e-308 (low-normal > DBL_MIN) scaling
R_hi_sq:.la.matrix_sqrt[1e308*.la.eye 2;()!()];
.tst.assert_approx["matrix_sqrt 1e308 scale";abs R_hi_sq;1e154*.la.eye 2;1e140];
R_hi_inv:.la.matrix_sqrt[1e308*.la.eye 2;enlist[`inverse]!enlist 1b];
.tst.assert_approx["matrix_sqrt 1e308 inverse";abs R_hi_inv;1e-154*.la.eye 2;1e-167];
R_lo_sq:.la.matrix_sqrt[3e-308*.la.eye 2;enlist[`threshold]!enlist 0f];
.tst.assert_approx["matrix_sqrt 3e-308 scale";abs R_lo_sq;(sqrt 3e-308)*.la.eye 2;1e-167];
R_lo_inv:.la.matrix_sqrt[3e-308*.la.eye 2;`inverse`threshold!(1b;0f)];
.tst.assert_approx["matrix_sqrt 3e-308 inverse";abs R_lo_inv;(1f%sqrt 3e-308)*.la.eye 2;1e140];
H4:(1 1 1 1f;1 1 -1 -1f;1 -1 1 -1f;1 -1 -1 1f);
R_h4_hi:.la.matrix_sqrt[1e308*H4;()!()];
.tst.assert["matrix_sqrt 1e308*H4 finite";not any (null raze R_h4_hi) or 0w=abs raze R_h4_hi];
.tst.assert_approx["matrix_sqrt 1e308*H4 (R/1e154)'(R/1e154)=2I";(flip R_h4_hi%1e154) mmu R_h4_hi%1e154;2f*.la.eye 4;1e-12];
R_h4_inv:.la.matrix_sqrt[1e308*H4;enlist[`inverse]!enlist 1b];
.tst.assert["matrix_sqrt 1e308*H4 inverse finite";not any (null raze R_h4_inv) or 0w=abs raze R_h4_inv];
.tst.assert_approx["matrix_sqrt 1e308*H4 inverse (R*1e154)(R*1e154)'=0.5I";(R_h4_inv*1e154) mmu flip R_h4_inv*1e154;0.5*.la.eye 4;1e-12];

/ Nullspace + inverse rejects zero singular values (full=0b and full=1b)
.tst.assert_throws["matrix_sqrt nullspace+inverse zero sv (1,0) full=0b throws";{.la.matrix_sqrt[(1 0f;0 0f);`nullspace`inverse!(1b;1b)]}];
.tst.assert_throws["matrix_sqrt nullspace+inverse zero sv (1,0) full=1b throws";{.la.matrix_sqrt[(1 0f;0 0f);`nullspace`inverse`full!(1b;1b;1b)]}];
.tst.assert_throws["matrix_sqrt nullspace+inverse mixed zero sv throws";{.la.matrix_sqrt[(1 0 0f;0 1e-10 0f;0 0 0f);`nullspace`inverse`threshold!(1b;1b;1e-4)]}];
.tst.assert_throws["matrix_sqrt nullspace+inverse Z33 full=0b throws";{.la.matrix_sqrt[Z33;`nullspace`inverse!(1b;1b)]}];
.tst.assert_throws["matrix_sqrt nullspace+inverse Z33 full=1b throws";{.la.matrix_sqrt[Z33;`nullspace`inverse`full!(1b;1b;1b)]}];

/ Validation
.tst.assert_throws["matrix_sqrt non-square throws";{.la.matrix_sqrt[(1 2 3f;4 5 6f);()!()]}];
.tst.assert_throws["matrix_sqrt empty throws";{.la.matrix_sqrt[();()!()]}];
.tst.assert_throws["matrix_sqrt non-finite throws";{.la.matrix_sqrt[(1 0w;0 1f);()!()]}];
.tst.assert_throws["matrix_sqrt non-dict opts throws";{.la.matrix_sqrt[.la.eye 2;0b]}];
.tst.assert_throws["matrix_sqrt unknown opt throws";{.la.matrix_sqrt[.la.eye 2;enlist[`extra]!enlist 1b]}];
.tst.assert_throws["matrix_sqrt non-bool inverse throws";{.la.matrix_sqrt[.la.eye 2;enlist[`inverse]!enlist 1]}];
.tst.assert_throws["matrix_sqrt non-bool full throws";{.la.matrix_sqrt[.la.eye 2;enlist[`full]!enlist `yes]}];
.tst.assert_throws["matrix_sqrt non-bool nullspace throws";{.la.matrix_sqrt[.la.eye 2;enlist[`nullspace]!enlist 0]}];
.tst.assert_throws["matrix_sqrt negative threshold throws";{.la.matrix_sqrt[.la.eye 2;enlist[`threshold]!enlist -1e-15]}];
.tst.assert_throws["matrix_sqrt null threshold throws";{.la.matrix_sqrt[.la.eye 2;enlist[`threshold]!enlist 0n]}];
.tst.assert_throws["matrix_sqrt inf threshold throws";{.la.matrix_sqrt[.la.eye 2;enlist[`threshold]!enlist 0w]}];

/=============================================================================
/ 3. .la.stationary_solve edge cases & validation
/=============================================================================
-1 "\nTesting .la.stationary_solve unit & validation:";
/ 2D single-column (n x 1) and 1x1 preserve 2D shape
x_s1:.la.stationary_solve[0.5 0.25;(enlist 1f;enlist 2f;enlist 3f)];
.tst.assert_equal["stationary_solve n x 1 shape";.tst._shape x_s1;3 1];
.tst.assert_approx["stationary_solve n x 1 matches 1D";raze x_s1;.la.stationary_solve[0.5 0.25;1 2 3f];1e-14];
.tst.assert_equal["stationary_solve 1x1 2D";.la.stationary_solve[`float$();enlist enlist 4.5];enlist enlist 4.5];
/ Integer inputs
ss_int:.la.stationary_solve[enlist 0;1 2];
.tst.assert_equal["stationary_solve int inputs type 9h";type ss_int;9h];
.tst.assert_approx["stationary_solve int inputs";ss_int;1 2f;1e-14];
ss_int1:.la.stationary_solve[`float$();enlist 4];
.tst.assert_equal["stationary_solve n=1 int type 9h";type ss_int1;9h];
.tst.assert_equal["stationary_solve n=1 int value";ss_int1;enlist 4f];
/ 1-D zero RHS, overflow rescue, and unscaled wide-range preservation
.tst.assert_equal["stationary_solve 1D zero RHS";.la.stationary_solve[enlist 0.5;0 0f];0 0f];
x_res1:.la.stationary_solve[enlist 100f;1e307 1e307f];
.tst.assert_approx["stationary_solve 1D overflow rescue exact";x_res1%(1e307%101f);1 1f;1e-13];
.tst.assert_approx["stationary_solve 1D overflow rescue T*x=b";(1 100f;100 1f) mmu x_res1%1e305;100 100f;1e-12];
X_res2:.la.stationary_solve[enlist 100f;flip (1e307 1e307f;1 2f)];
.tst.assert_approx["stationary_solve 2D overflow rescue col 0";X_res2[;0]%(1e307%101f);1 1f;1e-13];
.tst.assert_approx["stationary_solve 2D overflow rescue col 1";X_res2[;1];199 98f%9999f;1e-13];
x_res_s2:.la.stationary_solve[0 1e40;1e305 1e305 0f];
.tst.assert_approx["stationary_solve Stage-2 rescue x[1]=1e305";x_res_s2[1]%1e305;1f;1e-13];
.tst.assert_approx["stationary_solve Stage-2 rescue x[2]=1e265";x_res_s2[2]%1e265;1f;1e-13];
.tst.assert_approx["stationary_solve Stage-2 rescue T*x=b";(1 0 1e40;0 1 0f;1e40 0 1f) mmu x_res_s2%1e305;1 1 0f;1e-12];
x_hi_sm:.la.stationary_solve[enlist 0f;1e308 1e-20];
.tst.assert_approx["stationary_solve 1D [1e308,1e-20] preserves 1e-20";x_hi_sm[1]%1e-20;1f;1e-14];
X_hi_sm:.la.stationary_solve[enlist 0f;flip (1e308 1e-20;1 2f)];
.tst.assert_approx["stationary_solve 2D [1e308,1e-20] preserves 1e-20";X_hi_sm[1;0]%1e-20;1f;1e-14];
/ Extra r elements beyond n-1 ignored
.tst.assert_approx["stationary_solve extra r ignored";.la.stationary_solve[0.5 0.25 0.99;1 2f];.la.stationary_solve[enlist 0.5;1 2f];1e-14];
/ Untyped empty r=(), indefinite nonsingular r, and extreme RHS scaling
.tst.assert_equal["stationary_solve untyped empty r n=1";.la.stationary_solve[();enlist 4.5];enlist 4.5];
.tst.assert_throws["stationary_solve untyped empty r n=2 throws";{.la.stationary_solve[();1 2f]}];
x_indef:.la.stationary_solve[enlist 2f;3 5f];
.tst.assert_approx["stationary_solve indefinite nonsingular T*x=b";(1 2f;2 1f) mmu x_indef;3 5f;1e-14];
T_3:(1 0.5 0.25;0.5 1 0.5;0.25 0.5 1f);
x_hi_1d:.la.stationary_solve[0.5 0.25;1e308*0.2 0.2 0.2f];
.tst.assert_approx["stationary_solve 1e308 1D RHS";T_3 mmu x_hi_1d%1e308;0.2 0.2 0.2f;1e-13];
x_lo_1d:.la.stationary_solve[0.5 0.25;3e-308*1 2 3f];
.tst.assert_approx["stationary_solve 3e-308 1D RHS";T_3 mmu x_lo_1d%3e-308;1 2 3f;1e-13];
B_sc:(0.2 0.1;0.2 -0.1;0.2 0.2f);
X_hi_2d:.la.stationary_solve[0.5 0.25;1e308*B_sc];
.tst.assert_approx["stationary_solve 1e308 2D RHS";T_3 mmu X_hi_2d%1e308;B_sc;1e-13];
X_lo_2d:.la.stationary_solve[0.5 0.25;3e-308*B_sc];
.tst.assert_approx["stationary_solve 3e-308 2D RHS";T_3 mmu X_lo_2d%3e-308;B_sc;1e-13];
B_mix:flip (0.2e308*1 1 1f;1e-20*1 2 3f);
X_mix:.la.stationary_solve[0.5 0.25;B_mix];
.tst.assert_approx["stationary_solve 2D mixed-scale small col";.tst._max_rel[X_mix[;1];.la.stationary_solve[0.5 0.25;1e-20*1 2 3f]];0f;1e-12];
.tst.assert_approx["stationary_solve 2D mixed-scale large col";T_3 mmu X_mix[;0]%1e308;0.2 0.2 0.2f;1e-12];
x_wdr:.la.stationary_solve[enlist 0f;1e200 1e-130];
.tst.assert_approx["stationary_solve 1D wide range x[0]";x_wdr[0]%1e200;1f;1e-14];
.tst.assert_approx["stationary_solve 1D wide range x[1] preserved";x_wdr[1]%1e-130;1f;1e-14];
.tst.assert_throws["stationary_solve 1D overflow throws";{.la.stationary_solve[enlist 0.5;1.5e308*1 -1f]}];
.tst.assert_throws["stationary_solve 2D overflow throws";{.la.stationary_solve[enlist 0.5;1.5e308*(1 0f;-1 0f)]}];

/ Singular Toeplitz and invalid arguments
.tst.assert_throws["stationary_solve singular r=[1] throws";{.la.stationary_solve[enlist 1f;1 2f]}];
.tst.assert_throws["stationary_solve singular r=[-1] throws";{.la.stationary_solve[enlist -1f;1 2f]}];
.tst.assert_throws["stationary_solve singular n=3 r=[0.9,0.62] throws";{.la.stationary_solve[0.9 0.62f;1 2 3f]}];
.tst.assert_throws["stationary_solve singular n=3 r=[0,1] throws";{.la.stationary_solve[0 1f;1 2 3f]}];
.tst.assert_throws["stationary_solve empty-col 2D b throws";{.la.stationary_solve[enlist 0.5;(();())]}];
.tst.assert_throws["stationary_solve short r throws";{.la.stationary_solve[enlist 0.5;1 2 3f]}];
.tst.assert_throws["stationary_solve empty b throws";{.la.stationary_solve[enlist 0.5;`float$()]}];
.tst.assert_throws["stationary_solve non-1D r throws";{.la.stationary_solve[(0.5 0.25;0.25 0.5);1 2 3f]}];
.tst.assert_throws["stationary_solve scalar r throws";{.la.stationary_solve[0.5;1 2f]}];
.tst.assert_throws["stationary_solve scalar b throws";{.la.stationary_solve[`float$();1f]}];
.tst.assert_throws["stationary_solve non-finite r throws";{.la.stationary_solve[enlist 0n;1 2f]}];
.tst.assert_throws["stationary_solve non-finite b throws";{.la.stationary_solve[enlist 0.5;1 0w]}];
.tst.assert_throws["stationary_solve 0W in r throws";{.la.stationary_solve[enlist 0W;1 2f]}];
.tst.assert_throws["stationary_solve jagged 2D b throws";{.la.stationary_solve[enlist 0.5;(1 2f;enlist 3f)]}];

/=============================================================================
/ 4. .la.transf_constraints edge cases & validation
/=============================================================================
-1 "\nTesting .la.transf_constraints unit & validation:";
T_12:.la.transf_constraints enlist 1 1;
.tst.assert["transf_constraints int 1x2 float rows 9h";all 9h=type each T_12];
.tst.assert_equal["transf_constraints int 1x2 shape";.tst._shape T_12;2 1];
.tst.assert_approx["transf_constraints int 1x2 C*T=0";(enlist 1 1f) mmu T_12;enlist enlist 0f;1e-14];
.tst.assert_approx["transf_constraints int 1x2 T'T=I";(flip T_12) mmu T_12;enlist enlist 1f;1e-14];

/ Degenerate m >= p returns p empty float rows (shape p x 0)
.tst.assert_equal["transf_constraints m=p returns p empty float rows";.la.transf_constraints .la.eye 2;2#enlist `float$()];
.tst.assert_equal["transf_constraints m=p shape 2x0";.tst._shape .la.transf_constraints .la.eye 2;2 0];
.tst.assert_equal["transf_constraints m>p returns p empty float rows";.la.transf_constraints (1 0f;0 1f;1 1f);2#enlist `float$()];
.tst.assert_equal["transf_constraints 1x1 returns 1 empty float row";.la.transf_constraints enlist enlist 5f;1#enlist `float$()];

/ Rank-deficient C and extreme scaling
C_rdef:(1 1 1 1f;2 2 2 2f);
T_rdef:.la.transf_constraints C_rdef;
.tst.assert_equal["transf_constraints rank-deficient shape 4x2";.tst._shape T_rdef;4 2];
.tst.assert_approx["transf_constraints rank-deficient C*T=0";C_rdef mmu T_rdef;2#enlist 2#0f;1e-14];
.tst.assert_approx["transf_constraints rank-deficient T'T=I";(flip T_rdef) mmu T_rdef;.la.eye 2;1e-14];
T_hi_c:.la.transf_constraints enlist 1e308*1 1 1f;
.tst.assert_approx["transf_constraints 1e308 T'T=I";(flip T_hi_c) mmu T_hi_c;.la.eye 2;1e-14];
.tst.assert_approx["transf_constraints 1e308 C*T=0";(enlist 1 1 1f) mmu T_hi_c;enlist 0 0f;1e-14];
T_lo_c:.la.transf_constraints enlist 3e-308*1 1 1f;
.tst.assert_approx["transf_constraints 3e-308 T'T=I";(flip T_lo_c) mmu T_lo_c;.la.eye 2;1e-14];
.tst.assert_approx["transf_constraints 3e-308 C*T=0";(enlist 1 1 1f) mmu T_lo_c;enlist 0 0f;1e-14];

/ Validation
.tst.assert_throws["transf_constraints empty throws";{.la.transf_constraints ()}];
.tst.assert_throws["transf_constraints 1D throws";{.la.transf_constraints 1 2 3f}];
.tst.assert_throws["transf_constraints non-finite throws";{.la.transf_constraints enlist 1 0n 2f}];
.tst.assert_throws["transf_constraints jagged throws";{.la.transf_constraints (1 2f;1 2 3f)}];

/=============================================================================
/ 5. .la.pinv_ext edge cases & validation
/=============================================================================
-1 "\nTesting .la.pinv_ext unit & validation:";
/ Moore-Penrose 4 axioms
Amp2:(1 2 3f;2 4 6f;1 0 1f;0 2 2f);
pe2:.la.pinv_ext[Amp2;0n];
Ap2:pe2`pinv;
.tst.assert_approx["pinv_ext axiom 1: A A+ A = A";(Amp2 mmu Ap2) mmu Amp2;Amp2;1e-12];
.tst.assert_approx["pinv_ext axiom 2: A+ A A+ = A+";(Ap2 mmu Amp2) mmu Ap2;Ap2;1e-12];
.tst.assert_approx["pinv_ext axiom 3: (A A+)' = A A+";Amp2 mmu Ap2;flip Amp2 mmu Ap2;1e-12];
.tst.assert_approx["pinv_ext axiom 4: (A+ A)' = A+ A";Ap2 mmu Amp2;flip Ap2 mmu Amp2;1e-12];

/ rcond boundary behavior: rcond=0f retains tiny sv; rcond=1f zeros all
pe_r0:.la.pinv_ext[(1 0f;0 1e-20);0f];
.tst.assert_approx["pinv_ext rcond=0 retains 1e-20";(pe_r0`pinv)[1;1]%1e20;1f;1e-12];
pe_455:.la.pinv_ext[(455 0f;0f,455f*1e-15);1e-15];
.tst.assert_equal["pinv_ext diag(455,455e-15) rcond=1e-15 zeros sv1";(pe_455`pinv)[1;1];0f];
pe_r1:.la.pinv_ext[.la.eye 2;1f];
.tst.assert_equal["pinv_ext rcond=1 returns zeros";pe_r1`pinv;(0 0f;0 0f)];
.tst.assert_approx["pinv_ext rcond=1 preserves sv";pe_r1`sv;1 1f;1e-14];
pe_rect0:.la.pinv_ext[(1 0 0f;0 1 0f);1f];
.tst.assert_equal["pinv_ext rect rk=0 shape 3x2";.tst._shape pe_rect0`pinv;3 2];
.tst.assert_equal["pinv_ext rect rk=0 zeros 3x2";pe_rect0`pinv;3#enlist 2#0f];
pe_11:.la.pinv_ext[enlist enlist 4f;0n];
.tst.assert_equal["pinv_ext 1x1 shape";.tst._shape pe_11`pinv;1 1];
.tst.assert_approx["pinv_ext 1x1 pinv";pe_11`pinv;enlist enlist 0.25;1e-14];
.tst.assert_approx["pinv_ext 1x1 sv";pe_11`sv;enlist 4f;1e-14];
pe_31:.la.pinv_ext[(enlist 3f;enlist 4f;enlist 0f);0n];
.tst.assert_equal["pinv_ext 3x1 shape";.tst._shape pe_31`pinv;1 3];
.tst.assert_approx["pinv_ext 3x1 pinv";pe_31`pinv;enlist 0.12 0.16 0f;1e-14];
.tst.assert_approx["pinv_ext 3x1 sv";pe_31`sv;enlist 5f;1e-14];
pe_int:.la.pinv_ext[(2 0;0 4);0];
.tst.assert["pinv_ext int A pinv float rows 9h";all 9h=type each pe_int`pinv];
.tst.assert_equal["pinv_ext int A sv type 9h";type pe_int`sv;9h];
.tst.assert_approx["pinv_ext int A and int rcond=0";pe_int`pinv;(0.5 0f;0 0.25);1e-14];

/ Extreme scale & multiscale
H4_p:1e308*H4;
if[0f<5e-324;
  pe_hi:.la.pinv_ext[H4_p;0n];
  .tst.assert_approx["pinv_ext 1e308 Hadamard A*A+=I";H4_p mmu pe_hi`pinv;.la.eye 4;1e-12];
  .tst.assert_equal["pinv_ext 1e308 Hadamard sv=4#0w";pe_hi`sv;4#0w];
  pe_h5:.la.pinv_ext[0.5e308*H4;0n];
  .tst.assert_approx["pinv_ext 0.5e308 Hadamard A*A+=I";(0.5e308*H4) mmu pe_h5`pinv;.la.eye 4;1e-12];
  .tst.assert_approx["pinv_ext 0.5e308 Hadamard sv";.tst._max_rel[pe_h5`sv;4#1e308];0f;1e-12]];
pe_lo:.la.pinv_ext[3e-308*H4;0n];
.tst.assert_approx["pinv_ext 3e-308 Hadamard A*A+=I";(3e-308*H4) mmu pe_lo`pinv;.la.eye 4;1e-12];
.tst.assert_approx["pinv_ext 3e-308 Hadamard sv";.tst._max_rel[pe_lo`sv;4#6e-308];0f;1e-12];
pe_ms:.la.pinv_ext[(1e295 0f;0 1e-20);0f];
.tst.assert_approx["pinv_ext multiscale (1e295,1e-20) pinv[0;0]";(pe_ms`pinv)[0;0]%1e-295;1f;1e-12];
.tst.assert_approx["pinv_ext multiscale (1e295,1e-20) pinv[1;1]";(pe_ms`pinv)[1;1]%1e20;1f;1e-8];
.tst.assert_equal["pinv_ext multiscale (1e295,1e-20) off-diag 0";((pe_ms`pinv)[0;1];(pe_ms`pinv)[1;0]);0 0f];
.tst.assert_approx["pinv_ext multiscale (1e295,1e-20) sv[0]";(pe_ms`sv)[0]%1e295;1f;1e-12];
.tst.assert_approx["pinv_ext multiscale (1e295,1e-20) sv[1]";(pe_ms`sv)[1]%1e-20;1f;1e-8];
A_ms_h4:flip (3#flip 1e308*H4),enlist 0 0 0 1e-110;
pe_msh4:.la.pinv_ext[A_ms_h4;0n];
.tst.assert["pinv_ext multiscale 1e308/1e-110 no 0n sv";not any null pe_msh4`sv];
.tst.assert["pinv_ext multiscale 1e308/1e-110 finite pinv";not any (null raze pe_msh4`pinv) or 0w=abs raze pe_msh4`pinv];
.tst.assert_approx["pinv_ext multiscale 1e308/1e-110 tiny sv";(pe_msh4`sv)[3]%1e-110;0.5;1e-10];
.tst.assert_throws["pinv_ext reciprocal overflow throws";{.la.pinv_ext[1e-305*(1 0 0f;0 1 1f;0f,1f,1f+1e-10);0n]}];
if[0f<5e-324;
  s2_pmo:sqrt 0.5; Q2_pmo:((s2_pmo;neg s2_pmo);(s2_pmo;s2_pmo));
  A_pmo:(Q2_pmo mmu .la.diag_matrix 0.5e-308 0.505e-308) mmu flip Q2_pmo;
  .tst.assert_throws["pinv_ext post-matmul vk mmu ut overflow throws";{.la.pinv_ext[A_pmo;0n]}]];

/ Validation
.tst.assert_throws["pinv_ext empty throws";{.la.pinv_ext[();0n]}];
.tst.assert_throws["pinv_ext 1D throws";{.la.pinv_ext[1 2 3f;0n]}];
.tst.assert_throws["pinv_ext non-finite A throws";{.la.pinv_ext[(1 0w;0 1f);0n]}];
.tst.assert_throws["pinv_ext negative rcond throws";{.la.pinv_ext[.la.eye 2;-1e-15]}];
.tst.assert_throws["pinv_ext inf rcond throws";{.la.pinv_ext[.la.eye 2;0w]}];
.tst.assert_throws["pinv_ext 0W rcond throws";{.la.pinv_ext[.la.eye 2;0W]}];
.tst.assert_throws["pinv_ext 0N rcond throws";{.la.pinv_ext[.la.eye 2;0N]}];
.tst.assert_throws["pinv_ext 0Ne rcond throws";{.la.pinv_ext[.la.eye 2;0Ne]}];
.tst.assert_throws["pinv_ext vector rcond throws";{.la.pinv_ext[.la.eye 2;1e-15 1e-15]}];
.tst.assert_throws["pinv_ext symbol rcond throws";{.la.pinv_ext[.la.eye 2;`auto]}];

/=============================================================================
/ 6. .la.matrix_rank edge cases & validation
/=============================================================================
-1 "\nTesting .la.matrix_rank unit & validation:";
/ All-zero matrix returns 0 across all 3 methods (including ip, where sm raises)
{[m]
  r:.la.matrix_rank[Z33;enlist[`method]!enlist m];
  .tst.assert_equal["matrix_rank zero(",string[m],") = 0";r;0];
  .tst.assert_equal["matrix_rank zero explicit tol(",string[m],") = 0";.la.matrix_rank[Z33;`method`tol!(m;1e-5)];0];
 } each `qr`svd`ip;

/ Rank-deficient tol=0f and exact val==tol boundaries (_count_gt_scaled mutants)
{[m]
  .tst.assert_equal["matrix_rank (1 0;0 0) tol=0(",string[m],")=1";.la.matrix_rank[(1 0f;0 0f);`method`tol!(m;0f)];1];
  .tst.assert_equal["matrix_rank (1 0;0 0) tol=1(",string[m],")=0";.la.matrix_rank[(1 0f;0 0f);`method`tol!(m;1f)];0];
 } each `qr`svd`ip;
{[m]
  .tst.assert_equal["matrix_rank 3e-308*(1 0;0 0) tol=0(",string[m],")=1";.la.matrix_rank[3e-308*(1 0f;0 0f);`method`tol!(m;0f)];1];
  .tst.assert_equal["matrix_rank 3e-308*(1 0;0 0) tol=3e-308(",string[m],")=0";.la.matrix_rank[3e-308*(1 0f;0 0f);`method`tol!(m;3e-308)];0];
  .tst.assert_equal["matrix_rank 1e308*(1 0;0 0.5) tol=0.5e308(",string[m],")=1";.la.matrix_rank[1e308*(1 0f;0 0.5f);`method`tol!(m;0.5e308)];1];
 } each `qr`svd;

/ 1x1 zero and non-zero, 1x4, 4x1
{[m]
  .tst.assert_equal["matrix_rank 1x1 zero(",string[m],")";.la.matrix_rank[enlist enlist 0f;enlist[`method]!enlist m];0];
  .tst.assert_equal["matrix_rank 1x1 nonzero(",string[m],")";.la.matrix_rank[enlist enlist 5f;enlist[`method]!enlist m];1];
  .tst.assert_equal["matrix_rank 1x4(",string[m],")";.la.matrix_rank[enlist 1 2 3 4f;enlist[`method]!enlist m];1];
  .tst.assert_equal["matrix_rank 4x1(",string[m],")";.la.matrix_rank[enlist each 1 2 3 4f;enlist[`method]!enlist m];1];
 } each `qr`svd`ip;

/ Zero col 0 + near-zero rounding noise in collinear col (kills unpivoted tol=0 bug)
A_zcol_noise:(0 1 2f;0 2 4f;0f,3f,6f+1e-15);
.tst.assert_equal["matrix_rank zero_col0+noise qr=1";.la.matrix_rank[A_zcol_noise;enlist[`method]!enlist `qr];1];
.tst.assert_equal["matrix_rank zero_col0+noise svd=1";.la.matrix_rank[A_zcol_noise;enlist[`method]!enlist `svd];1];
.tst.assert_equal["matrix_rank zero_col0+noise ip=1";.la.matrix_rank[A_zcol_noise;enlist[`method]!enlist `ip];1];

/ Extreme scales across all 3 methods
{[m]
  .tst.assert_equal["matrix_rank 1e200(",string[m],")";.la.matrix_rank[1e200*.la.eye 3;enlist[`method]!enlist m];3];
  .tst.assert_equal["matrix_rank 1e-200(",string[m],")";.la.matrix_rank[1e-200*.la.eye 3;enlist[`method]!enlist m];3];
  .tst.assert_equal["matrix_rank 1e308*H4(",string[m],")";.la.matrix_rank[H4_p;enlist[`method]!enlist m];4];
  .tst.assert_equal["matrix_rank 5e-324*I2(",string[m],")";.la.matrix_rank[5e-324*.la.eye 2;enlist[`method]!enlist m];$[0f<5e-324;2;0]];
  .tst.assert_equal["matrix_rank 3e-308*I2 auto(",string[m],")";.la.matrix_rank[3e-308*.la.eye 2;enlist[`method]!enlist m];2];
  .tst.assert_equal["matrix_rank multiscale 1e308/1e-110 tol=0(",string[m],")";.la.matrix_rank[A_ms_h4;`method`tol!(m;0f)];4];
 } each `qr`svd`ip;
.tst.assert_equal["matrix_rank default method=qr vs ip (A_ms_h4)";.la.matrix_rank[A_ms_h4;()!()];3];
.tst.assert_equal["matrix_rank multiscale 1e308/1e-110 auto(qr)";.la.matrix_rank[A_ms_h4;enlist[`method]!enlist `qr];3];
.tst.assert_equal["matrix_rank multiscale 1e308/1e-110 auto(svd)";.la.matrix_rank[A_ms_h4;enlist[`method]!enlist `svd];3];
.tst.assert_equal["matrix_rank multiscale 1e308/1e-110 auto(ip)";.la.matrix_rank[A_ms_h4;enlist[`method]!enlist `ip];4];

/ Multiscale and extreme-scale explicit tol
A_ms_r:(1e200 0f;0 1e-130);
A_ms_ext:(1e300 0f;0 1e-307);
{[m]
  .tst.assert_equal["matrix_rank multiscale tol=0(",string[m],")";.la.matrix_rank[A_ms_r;`method`tol!(m;0f)];2];
  .tst.assert_equal["matrix_rank multiscale tol=1e-140(",string[m],")";.la.matrix_rank[A_ms_r;`method`tol!(m;1e-140)];2];
  .tst.assert_equal["matrix_rank (1e300,1e-307) tol=0(",string[m],")";.la.matrix_rank[A_ms_ext;`method`tol!(m;0f)];2];
  .tst.assert_equal["matrix_rank (1e300,1e-307) tol=1e-310(",string[m],")";.la.matrix_rank[A_ms_ext;`method`tol!(m;1e-310)];2];
 } each `qr`svd`ip;
.tst.assert_equal["matrix_rank H4_p tol=1e308(qr)";.la.matrix_rank[H4_p;`method`tol!(`qr;1e308)];4];
.tst.assert_equal["matrix_rank H4_p tol=1e308(svd)";.la.matrix_rank[H4_p;`method`tol!(`svd;1e308)];4];
.tst.assert_equal["matrix_rank H4_p tol=1e-20(qr)";.la.matrix_rank[H4_p;`method`tol!(`qr;1e-20)];4];
.tst.assert_equal["matrix_rank H4_p tol=1e-20(svd)";.la.matrix_rank[H4_p;`method`tol!(`svd;1e-20)];4];
.tst.assert_equal["matrix_rank multiscale tol=1e-100(qr)";.la.matrix_rank[A_ms_r;`method`tol!(`qr;1e-100)];1];
.tst.assert_equal["matrix_rank multiscale tol=1e-100(svd)";.la.matrix_rank[A_ms_r;`method`tol!(`svd;1e-100)];1];
.tst.assert_equal["matrix_rank multiscale tol=1e-100(ip)";.la.matrix_rank[A_ms_r;`method`tol!(`ip;1e-100)];2];
.tst.assert_equal["matrix_rank 3e-308*I2 tol=1e-300(qr)";.la.matrix_rank[3e-308*.la.eye 2;`method`tol!(`qr;1e-300)];0];
.tst.assert_equal["matrix_rank 3e-308*I2 tol=1e-300(svd)";.la.matrix_rank[3e-308*.la.eye 2;`method`tol!(`svd;1e-300)];0];
.tst.assert_equal["matrix_rank 3e-308*I2 tol=1e-300(ip)";.la.matrix_rank[3e-308*.la.eye 2;`method`tol!(`ip;1e-300)];2];

/ _parse_opts hardening (duplicate keys, empty table-valued dict, typed empty keys, attrs, null sym key)
.tst.assert_throws["opts duplicate keys invalid trailing throws";{.la.matrix_rank[.la.eye 2;`method`method!(`qr;`bogus)]}];
.tst.assert_throws["opts duplicate keys valid trailing throws";{.la.matrix_rank[.la.eye 2;`method`method!(`qr;`svd)]}];
.tst.assert_throws["opts duplicate tol keys throws";{.la.matrix_rank[.la.eye 2;`tol`tol!(1e-5;-1f)]}];
.tst.assert_throws["opts empty table-valued dict throws";{.la.matrix_rank[.la.eye 2;(`$())!([] a:())]}];
.tst.assert_throws["opts unkeyed table throws";{.la.matrix_rank[.la.eye 2;([] a:1 2)]}];
.tst.assert_throws["opts non-empty non-symbol key dict throws";{.la.matrix_rank[.la.eye 2;enlist[1]!enlist 1b]}];
.tst.assert_throws["opts empty long-keyed dict throws";{.la.matrix_rank[.la.eye 2;(`long$())!()]}];
.tst.assert_equal["opts empty symbol-keyed dict accepted";.la.matrix_rank[.la.eye 2;(`symbol$())!()];2];
.tst.assert_equal["opts s# step dict accepted";.la.matrix_rank[.la.eye 2;(`s#`method`tol)!(`svd;1e-5)];2];
.tst.assert_equal["opts u# unique dict accepted";.la.matrix_rank[.la.eye 2;(`u#`method`tol)!(`svd;1e-5)];2];
.tst.assert_equal["opts real -8h tol accepted";.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist 1e-5e];2];
.tst.assert_throws["opts null symbol key throws";{.la.matrix_rank[.la.eye 2;enlist[`]!enlist 1b]}];

/ Subnormal exact IEEE-754 threshold ordering (H4a equality, H4b strict inequality)
if[0f<5e-324;
  .tst.assert_equal["_cmp_scaled subnormal exact eq 4*55*5e-324";.la._cmp_scaled[55f*5e-324;4f;4f*55f*5e-324];0];
  tv_h4a:16f*59f*5e-324;
  A_h4a:.la.diag_matrix (1e308;1e308;1e308;tv_h4a);
  .tst.assert_equal["matrix_rank H4a subnormal eq(qr)=3";.la.matrix_rank[A_h4a;`method`tol!(`qr;tv_h4a)];3];
  .tst.assert_equal["matrix_rank H4a subnormal eq(svd)=3";.la.matrix_rank[A_h4a;`method`tol!(`svd;tv_h4a)];3];
  .tst.assert_equal["matrix_sqrt H4a subnormal eq rows=3";count .la.matrix_sqrt[A_h4a;enlist[`threshold]!enlist tv_h4a];3];
  .tst.assert_equal["matrix_sqrt H4a subnormal eq nullspace rows=0";count .la.matrix_sqrt[A_h4a;`nullspace`threshold!(1b;tv_h4a)];0];
  .tst.assert_equal["_cmp_scaled subnormal strict gt 6*1e-310";.la._cmp_scaled[1e-310;6f;5.99999999999983e-310];1];
  tv_h4b:5.99999999999983e-310;
  A_h4b:.la.diag_matrix (8#1e308),6e-310;
  .tst.assert_equal["matrix_rank H4b subnormal gt(qr)=9";.la.matrix_rank[A_h4b;`method`tol!(`qr;tv_h4b)];9];
  .tst.assert_equal["matrix_rank H4b subnormal gt(svd)=9";.la.matrix_rank[A_h4b;`method`tol!(`svd;tv_h4b)];9];
  .tst.assert_equal["matrix_sqrt H4b subnormal gt rows=9";count .la.matrix_sqrt[A_h4b;enlist[`threshold]!enlist tv_h4b];9];
  .tst.assert_equal["matrix_sqrt H4b subnormal gt nullspace rows=0";count .la.matrix_sqrt[A_h4b;`nullspace`threshold!(1b;tv_h4b)];0]];
.tst.assert_equal["matrix_rank 1x1 1+1e-14 svd tol=1 = 1";.la.matrix_rank[enlist enlist 1f+1e-14;`method`tol!(`svd;1f)];1];
.tst.assert_equal["matrix_rank rank-1 (1e200,1e-130) tol=0 svd=1";.la.matrix_rank[(1e200 1e-130;0 0f);`method`tol!(`svd;0f)];1];
.tst.assert_equal["matrix_rank rank-1 (1e200,1e-115) tol=0 svd=1";.la.matrix_rank[(1e200 1e-115;0 0f);`method`tol!(`svd;0f)];1];
if[0f<5e-324;
  .tst.assert_equal["matrix_rank rank-1 (1,5e-324) tol=0 svd=1";.la.matrix_rank[(1f,5e-324;0 0f);`method`tol!(`svd;0f)];1]];
.tst.assert_equal["matrix_rank tall (1,0;0,5e-16;0,0) qr=2 (n*eps)";.la.matrix_rank[(1 0f;0 5e-16;0 0f);enlist[`method]!enlist `qr];2];
.tst.assert_equal["matrix_rank default method=qr vs svd (tall 1,5e-16)";.la.matrix_rank[(1 0f;0 5e-16;0 0f);()!()];2];

/ Multiscale m>=7 near-DBL_MAX matrices (no Householder sub mmu v overflow)
Af7:(6#enlist (6#1.7e308),0f),enlist 0 0 0 0 0 0 1f;
.tst.assert_equal["matrix_rank Af7 auto(qr)=1";.la.matrix_rank[Af7;enlist[`method]!enlist `qr];1];
.tst.assert_equal["matrix_rank Af7 auto(svd)=1";.la.matrix_rank[Af7;enlist[`method]!enlist `svd];1];
.tst.assert_equal["matrix_rank Af7 auto(ip)=2";.la.matrix_rank[Af7;enlist[`method]!enlist `ip];2];
.tst.assert_equal["isestimable Af7 large rowspace=1b";.la.isestimable[1 1 1 1 1 1 0f;Af7];1b];
Af7_rk2:(6#enlist (6#1.7e308),0f),enlist (1.7e308;-1.7e308;1.7e308;-1.7e308;1.7e308;-1.7e308;1f);
{[m]
  .tst.assert_equal["matrix_rank Af7_rk2 auto(",string[m],")=2";.la.matrix_rank[Af7_rk2;enlist[`method]!enlist m];2];
 } each `qr`svd`ip;
.tst.assert_equal["isestimable Af7_rk2 rowspace=1b";.la.isestimable[1 1 1 1 1 1 0f;Af7_rk2];1b];
Af9b:(8#enlist (1.7e308;0f;1.7e308)),enlist (0f;1.7e308;1f);
.tst.assert_equal["matrix_rank Af9b auto(qr)=2";.la.matrix_rank[Af9b;enlist[`method]!enlist `qr];2];
.tst.assert_equal["matrix_rank Af9b tol=0(qr)=3";.la.matrix_rank[Af9b;`method`tol!(`qr;0f)];3];
.tst.assert_equal["matrix_rank Af9b auto(ip)=2";.la.matrix_rank[Af9b;enlist[`method]!enlist `ip];2];

/ Explicit tol=0f retains tiny positive diagonal; explicit tol=0n selects default
A_tiny_d:(1 0f;0 1e-20);
.tst.assert_equal["matrix_rank tol=0 qr=2";.la.matrix_rank[A_tiny_d;`method`tol!(`qr;0f)];2];
.tst.assert_equal["matrix_rank tol=0 svd=2";.la.matrix_rank[A_tiny_d;`method`tol!(`svd;0f)];2];
.tst.assert_equal["matrix_rank explicit tol=0n qr=1";.la.matrix_rank[A_tiny_d;`method`tol!(`qr;0n)];1];
.tst.assert_equal["matrix_rank explicit tol=0n svd=1";.la.matrix_rank[A_tiny_d;`method`tol!(`svd;0n)];1];

/ Validation
.tst.assert_throws["matrix_rank empty throws";{.la.matrix_rank[();()!()]}];
.tst.assert_throws["matrix_rank 1D throws";{.la.matrix_rank[1 2 3f;()!()]}];
.tst.assert_throws["matrix_rank non-finite throws";{.la.matrix_rank[(1 0n;0 1f);()!()]}];
.tst.assert_throws["matrix_rank non-dict opts throws";{.la.matrix_rank[.la.eye 2;`qr]}];
.tst.assert_throws["matrix_rank unknown opt throws";{.la.matrix_rank[.la.eye 2;enlist[`foo]!enlist 1]}];
.tst.assert_throws["matrix_rank unknown method throws";{.la.matrix_rank[.la.eye 2;enlist[`method]!enlist `lu]}];
.tst.assert_throws["matrix_rank symbol-vec method throws";{.la.matrix_rank[.la.eye 2;enlist[`method]!enlist `qr`svd]}];
.tst.assert_throws["matrix_rank string method throws";{.la.matrix_rank[.la.eye 2;enlist[`method]!enlist "qr"]}];
.tst.assert_throws["matrix_rank negative tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist -1e-10]}];
.tst.assert_throws["matrix_rank inf tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist 0w]}];
.tst.assert_throws["matrix_rank 0N tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist 0N]}];
.tst.assert_throws["matrix_rank symbol tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist `auto]}];

/=============================================================================
/ 7. .la.fullrank edge cases & validation
/=============================================================================
-1 "\nTesting .la.fullrank unit & validation:";
.tst.assert_equal["fullrank all-zero returns m empty float rows";.la.fullrank[Z33;()!()];3#enlist `float$()];
.tst.assert_equal["fullrank all-zero shape 3x0";.tst._shape .la.fullrank[Z33;()!()];3 0];
.tst.assert_equal["fullrank explicit r=0 returns m empty float rows";.la.fullrank[.la.eye 3;enlist[`r]!enlist 0];3#enlist `float$()];
fr_11:.la.fullrank[enlist enlist 5;()!()];
.tst.assert_equal["fullrank 1x1 shape";.tst._shape fr_11;1 1];
.tst.assert_approx["fullrank 1x1 norm=1";abs fr_11[0;0];1f;1e-14];
fr_int:.la.fullrank[(1 2;2 4;3 6);enlist[`r]!enlist 1i];
.tst.assert["fullrank int A float rows 9h";all 9h=type each fr_int];
.tst.assert_equal["fullrank int A and int32 r=1i shape";.tst._shape fr_int;3 1];
.tst.assert_approx["fullrank int A r=1i U'U=I";(flip fr_int) mmu fr_int;enlist enlist 1f;1e-14];
fr_sh:.la.fullrank[(1 2;2 4;3 6);enlist[`r]!enlist 1h];
.tst.assert_equal["fullrank short-int r=1h shape";.tst._shape fr_sh;3 1];
fr_over:.la.fullrank[(1 2;2 4;3 6);enlist[`r]!enlist 2];
.tst.assert_equal["fullrank r > actual_rank shape 3x2";.tst._shape fr_over;3 2];
.tst.assert_approx["fullrank r > actual_rank U'U=I";(flip fr_over) mmu fr_over;.la.eye 2;1e-12];
.tst.assert_equal["fullrank explicit r=0N auto";.tst._shape .la.fullrank[(1 2;2 4;3 6);enlist[`r]!enlist 0N];3 1];
fr_hi:.la.fullrank[1e308*.la.eye 2;()!()];
.tst.assert_approx["fullrank 1e308 U'U=I";(flip fr_hi) mmu fr_hi;.la.eye 2;1e-14];
fr_lo:.la.fullrank[3e-308*.la.eye 2;()!()];
.tst.assert_approx["fullrank 3e-308 U'U=I";(flip fr_lo) mmu fr_lo;.la.eye 2;1e-14];

/ Validation
.tst.assert_throws["fullrank empty throws";{.la.fullrank[();()!()]}];
.tst.assert_throws["fullrank 1D throws";{.la.fullrank[1 2 3f;()!()]}];
.tst.assert_throws["fullrank non-finite throws";{.la.fullrank[(1 0w;0 1f);()!()]}];
.tst.assert_throws["fullrank non-dict opts throws";{.la.fullrank[.la.eye 2;2]}];
.tst.assert_throws["fullrank unknown opt throws";{.la.fullrank[.la.eye 2;enlist[`k]!enlist 1]}];
.tst.assert_throws["fullrank negative r throws";{.la.fullrank[.la.eye 2;enlist[`r]!enlist -1]}];
.tst.assert_throws["fullrank r > min(m,n) throws";{.la.fullrank[(1 2 3f;4 5 6f);enlist[`r]!enlist 3]}];
.tst.assert_throws["fullrank float r throws";{.la.fullrank[.la.eye 2;enlist[`r]!enlist 1f]}];
.tst.assert_throws["fullrank 0W r throws";{.la.fullrank[.la.eye 2;enlist[`r]!enlist 0W]}];
.tst.assert_throws["fullrank 0Ni r throws";{.la.fullrank[.la.eye 2;enlist[`r]!enlist 0Ni]}];
.tst.assert_throws["fullrank 0Nh r throws";{.la.fullrank[.la.eye 2;enlist[`r]!enlist 0Nh]}];
.tst.assert_throws["fullrank 0n r throws";{.la.fullrank[.la.eye 2;enlist[`r]!enlist 0n]}];
.tst.assert_throws["fullrank vector r=1 2 throws invalid_arg";{.la.fullrank[.la.eye 2;enlist[`r]!enlist 1 2]}];
.tst.assert_throws["fullrank 1-elem vec r=enlist 1 throws invalid_arg";{.la.fullrank[.la.eye 2;enlist[`r]!enlist enlist 1]}];

/=============================================================================
/ 8. .la.isestimable edge cases & validation
/=============================================================================
-1 "\nTesting .la.isestimable unit & validation:";
.tst.assert_equal["isestimable 1x1 nonzero";.la.isestimable[enlist 2f;enlist enlist 3f];1b];
.tst.assert_equal["isestimable zero contrast on zero design";.la.isestimable[0 0f;(0 0f;0 0f)];1b];
.tst.assert_equal["isestimable nonzero contrast on zero design";.la.isestimable[1 0f;(0 0f;0 0f)];0b];
.tst.assert_equal["isestimable int inputs";.la.isestimable[1 -1 0;(1 0 1;0 1 1;1 0 1)];1b];
.tst.assert_equal["isestimable 1D non-estimable = 0b";.la.isestimable[1 0 0;(1 0 1;0 1 1)];0b];
.tst.assert_equal["isestimable 1xP 2D non-estimable = 0b";.la.isestimable[enlist 1 0 0;(1 0 1;0 1 1)];0b];
D8:(1 0f;0f,6e-16);
.tst.assert_equal["isestimable D8 row 0";.la.isestimable[1 0f;D8];1b];
.tst.assert_equal["isestimable D8 row 1";.la.isestimable[0 1f;D8];1b];
D8b:(1 0f;0f,1e-14);
.tst.assert_equal["isestimable D8b 20 rows";.la.isestimable[20#enlist 1 0f;D8b];1b];
.tst.assert_equal["isestimable multi-row mixed-scale non-estimable";.la.isestimable[(1 0f;0 1e-20);(1 0f;0 0f)];0b];
.tst.assert_equal["isestimable zero contrast row on nonzero D";.la.isestimable[(0 0f;1 0f);.la.eye 2];1b];
/ Contrast/design scale mismatch and uniform extreme scales
.tst.assert_equal["isestimable 1e20 contrast on eye(2)";.la.isestimable[1e20*1 0f;.la.eye 2];1b];
.tst.assert_equal["isestimable 1e-20 non-estimable contrast on rank-1 D";.la.isestimable[1e-20*0 1f;(1 0f;0 0f)];0b];
.tst.assert_equal["isestimable 1e-20 estimable contrast on eye(2)";.la.isestimable[1e-20*1 0f;.la.eye 2];1b];
.tst.assert_equal["isestimable 1e308 uniform estimable";.la.isestimable[1e308*1 -1 0f;1e308*(1 0 1f;0 1 1f)];1b];
.tst.assert_equal["isestimable 1e308 uniform non-estimable";.la.isestimable[1e308*1 0 0f;1e308*(1 0 1f;0 1 1f)];0b];
.tst.assert_equal["isestimable 3e-308 uniform estimable";.la.isestimable[3e-308*1 -1 0f;3e-308*(1 0 1f;0 1 1f)];1b];
.tst.assert_equal["isestimable 3e-308 uniform non-estimable";.la.isestimable[3e-308*1 0 0f;3e-308*(1 0 1f;0 1 1f)];0b];

/ Ill-conditioned Longley+collinear (16x8, rank 7, cond ~ 6.74e9) and well-conditioned cutoffs
X_lg:(
  1 83 234289 2356 1590 107608 1947f;
  1 88.5 259426 2325 1456 108632 1948f;
  1 88.2 258054 3682 1616 109773 1949f;
  1 89.5 284599 3351 1650 110929 1950f;
  1 96.2 328975 2099 3099 112075 1951f;
  1 98.1 346999 1932 3594 113270 1952f;
  1 99 365385 1870 3547 115094 1953f;
  1 100 363112 3578 3350 116219 1954f;
  1 101.2 397469 2904 3048 117388 1955f;
  1 104.6 419180 2822 2857 118734 1956f;
  1 108.4 442769 2936 2798 120445 1957f;
  1 110.8 444546 4681 2637 121950 1958f;
  1 112.6 482704 3813 2552 123366 1959f;
  1 114.2 502601 3931 2514 125368 1960f;
  1 115.7 518173 4806 2572 127852 1961f;
  1 116.9 554894 4007 2827 130081 1962f);
D_lg:{x,x[1]+x[2]} each X_lg;
.tst.assert_equal["isestimable Longley+collinear c0=1b";.la.isestimable[1 0 0 0 0 0 0 0f;D_lg];1b];
.tst.assert_equal["isestimable Longley+collinear c3=1b";.la.isestimable[0 0 0 1 0 0 0 0f;D_lg];1b];
.tst.assert_equal["isestimable Longley+collinear c6=1b";.la.isestimable[0 0 0 0 0 0 1 0f;D_lg];1b];
.tst.assert_equal["isestimable Longley+collinear c1=0b";.la.isestimable[0 1 0 0 0 0 0 0f;D_lg];0b];
.tst.assert_equal["isestimable Longley+collinear c2=0b";.la.isestimable[0 0 1 0 0 0 0 0f;D_lg];0b];
.tst.assert_equal["isestimable Longley+collinear (c0;c3;c6)=1b";.la.isestimable[(1 0 0 0 0 0 0 0f;0 0 0 1 0 0 0 0f;0 0 0 0 0 0 1 0f);D_lg];1b];
.tst.assert_equal["isestimable well-cond near-estimable 1e-12=0b";.la.isestimable[1f,1e-12;(1 0f;0 0f)];0b];
.tst.assert_equal["isestimable negative rank cutoff 3e-16=0b";.la.isestimable[0 1f;(1 0f;0f,3e-16)];0b];
.tst.assert_equal["isestimable 10x2 sv[1]=1e-15 < 10*eps=0b";.la.isestimable[0 1f;(1 0f;0f,1e-15),8#enlist 0 0f];0b];
.tst.assert_equal["isestimable ill-cond non-estimable (1,0,0.5) = 0b";.la.isestimable[1 0 0.5;(1 0 0f;0 1e-15 0f)];0b];
.tst.assert_equal["isestimable borderline Db exact row0 = 1b";.la.isestimable[1 0 0f;(1 0 0f;0 7e-16 0f)];1b];
.tst.assert_equal["isestimable borderline Db non-estimable = 0b";.la.isestimable[1 0 0.5;(1 0 0f;0 7e-16 0f)];0b];

/ Validation
.tst.assert_throws["isestimable col mismatch 1D throws";{.la.isestimable[1 0f;.la.eye 3]}];
.tst.assert_throws["isestimable col mismatch 2D throws";{.la.isestimable[(1 0f;0 1f);.la.eye 3]}];
.tst.assert_throws["isestimable empty C throws";{.la.isestimable[();.la.eye 2]}];
.tst.assert_throws["isestimable empty D throws";{.la.isestimable[1 0f;()]}];
.tst.assert_throws["isestimable 1D D throws";{.la.isestimable[1 0f;1 2f]}];
.tst.assert_throws["isestimable non-finite C throws";{.la.isestimable[1 0n;.la.eye 2]}];
.tst.assert_throws["isestimable non-finite D throws";{.la.isestimable[1 0f;(1 0w;0 1f)]}];
.tst.assert_throws["isestimable string C throws";{.la.isestimable["ab";.la.eye 2]}];
.tst.assert_throws["isestimable jagged 2D C throws";{.la.isestimable[(1 2f;enlist 3f);.la.eye 2]}];
