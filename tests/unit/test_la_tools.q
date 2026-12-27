/ test_la_tools.q — Unit & validation tests for Wave 2: statsmodels tools.linalg & tools.tools

-1 "\n--- Wave 2: LA Tools Unit & Validation Tests ---";

/=============================================================================
/ 1. .la.logdet_symm edge cases & validation
/=============================================================================
-1 "\nTesting .la.logdet_symm unit & validation:";
.tst.assert_approx["logdet_symm 1x1";.la.logdet_symm[enlist enlist 4f;()!()];log 4f;1e-14];
.tst.assert_approx["logdet_symm int matrix";.la.logdet_symm[(2 1;1 2);()!()];log 3f;1e-14];
.tst.assert_approx["logdet_symm matches logdet";.la.logdet_symm[(4 1f;1 3f);()!()];.la.logdet (4 1f;1 3f);1e-15];

/ Symmetry check with tight and loose tol
A_slight:(2f,1f+1e-11;1f,2f);
.tst.assert_throws["logdet_symm check_symm=1b tol=0 rejects 1e-11 asymmetry";{.la.logdet_symm[A_slight;`check_symm`tol!(1b;0f)]}];
.tst.assert_throws["logdet_symm check_symm=1b tol=1e-12 rejects 1e-11 asymmetry";{.la.logdet_symm[A_slight;`check_symm`tol!(1b;1e-12)]}];
.tst.assert_approx["logdet_symm check_symm=1b tol=1e-10 accepts 1e-11 asymmetry";.la.logdet_symm[A_slight;`check_symm`tol!(1b;1e-10)];log 3f;1e-9];
A_mod:(2f,1f+1e-8;1f,2f);
.tst.assert_approx["logdet_symm check_symm=1b tol=1e-6 accepts 1e-8 asymmetry";.la.logdet_symm[A_mod;`check_symm`tol!(1b;1e-6)];log 3f;1e-6];
.tst.assert_throws["logdet_symm check_symm=1b default tol rejects 1e-8 asymmetry";{.la.logdet_symm[A_mod;enlist[`check_symm]!enlist 1b]}];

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
.tst.assert_throws["logdet_symm negative tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist -1e-10]}];
.tst.assert_throws["logdet_symm null tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist 0n]}];
.tst.assert_throws["logdet_symm inf tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist 0w]}];
.tst.assert_throws["logdet_symm string tol throws";{.la.logdet_symm[(2 0f;0 2f);enlist[`tol]!enlist "1e-10"]}];

/=============================================================================
/ 2. .la.matrix_sqrt edge cases & validation
/=============================================================================
-1 "\nTesting .la.matrix_sqrt unit & validation:";
.tst.assert_approx["matrix_sqrt 1x1";.la.matrix_sqrt[enlist enlist 9f;()!()];enlist enlist 3f;1e-14];
.tst.assert_approx["matrix_sqrt 1x1 inverse";.la.matrix_sqrt[enlist enlist 4f;enlist[`inverse]!enlist 1b];enlist enlist 0.5;1e-14];
.tst.assert_approx["matrix_sqrt int matrix full";.la.matrix_sqrt[(4 0;0 9);enlist[`full]!enlist 1b];(2 0f;0 3f);1e-14];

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
.tst.assert_equal["matrix_sqrt SPD nullspace=1b full=0b empty";.la.matrix_sqrt[.la.eye 3;enlist[`nullspace]!enlist 1b];()];
.tst.assert_equal["matrix_sqrt SPD nullspace=1b full=1b zero 3x3";.la.matrix_sqrt[.la.eye 3;`nullspace`full!(1b;1b)];Z33];

/ threshold=0f retains tiny positive singular values
R_thr0:.la.matrix_sqrt[(1 0f;0 1e-20);enlist[`threshold]!enlist 0f];
.tst.assert_equal["matrix_sqrt threshold=0 retains 1e-20";.tst._shape R_thr0;2 2];
.tst.assert_approx["matrix_sqrt threshold=0 R'R=A";(flip R_thr0) mmu R_thr0;(1 0f;0 1e-20);1e-15];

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
.tst.assert_approx["stationary_solve int inputs";.la.stationary_solve[enlist 0;1 2];1 2f;1e-14];
/ Extra r elements beyond n-1 ignored
.tst.assert_approx["stationary_solve extra r ignored";.la.stationary_solve[0.5 0.25 0.99;1 2f];.la.stationary_solve[enlist 0.5;1 2f];1e-14];

/ Singular Toeplitz and invalid arguments
.tst.assert_throws["stationary_solve singular r=[1] throws";{.la.stationary_solve[enlist 1f;1 2f]}];
.tst.assert_throws["stationary_solve singular r=[-1] throws";{.la.stationary_solve[enlist -1f;1 2f]}];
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
.tst.assert_equal["transf_constraints int 1x2 shape";.tst._shape T_12;2 1];
.tst.assert_approx["transf_constraints int 1x2 C*T=0";(enlist 1 1f) mmu T_12;enlist enlist 0f;1e-14];
.tst.assert_approx["transf_constraints int 1x2 T'T=I";(flip T_12) mmu T_12;enlist enlist 1f;1e-14];

/ Degenerate m >= p returns p empty float rows (shape p x 0)
T_sq:.la.transf_constraints .la.eye 2;
.tst.assert["transf_constraints m=p returns p empty rows";(2=count T_sq) and all 0=count each T_sq];
T_over:.la.transf_constraints (1 0f;0 1f;1 1f);
.tst.assert["transf_constraints m>p returns p empty rows";(2=count T_over) and all 0=count each T_over];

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
pe_r1:.la.pinv_ext[.la.eye 2;1f];
.tst.assert_equal["pinv_ext rcond=1 returns zeros";pe_r1`pinv;(0 0f;0 0f)];
.tst.assert_approx["pinv_ext rcond=1 preserves sv";pe_r1`sv;1 1f;1e-14];
pe_int:.la.pinv_ext[(2 0;0 4);0];
.tst.assert_approx["pinv_ext int A and int rcond=0";pe_int`pinv;(0.5 0f;0 0.25);1e-14];

/ Extreme scale
H4_p:1e308*(1 1 1 1f;1 1 -1 -1f;1 -1 1 -1f;1 -1 -1 1f);
pe_hi:.la.pinv_ext[H4_p;0n];
.tst.assert_approx["pinv_ext 1e308 Hadamard A*A+=I";H4_p mmu pe_hi`pinv;.la.eye 4;1e-12];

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
 } each `qr`svd`ip;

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
 } each `qr`svd`ip;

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
.tst.assert_throws["matrix_rank string method throws";{.la.matrix_rank[.la.eye 2;enlist[`method]!enlist "qr"]}];
.tst.assert_throws["matrix_rank negative tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist -1e-10]}];
.tst.assert_throws["matrix_rank inf tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist 0w]}];
.tst.assert_throws["matrix_rank 0N tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist 0N]}];
.tst.assert_throws["matrix_rank symbol tol throws";{.la.matrix_rank[.la.eye 2;enlist[`tol]!enlist `auto]}];

/=============================================================================
/ 7. .la.fullrank edge cases & validation
/=============================================================================
-1 "\nTesting .la.fullrank unit & validation:";
fr_z:.la.fullrank[Z33;()!()];
.tst.assert["fullrank all-zero returns m empty rows";(3=count fr_z) and all 0=count each fr_z];
fr_r0:.la.fullrank[.la.eye 3;enlist[`r]!enlist 0];
.tst.assert["fullrank explicit r=0 returns m empty rows";(3=count fr_r0) and all 0=count each fr_r0];
fr_11:.la.fullrank[enlist enlist 5;()!()];
.tst.assert_equal["fullrank 1x1 shape";.tst._shape fr_11;1 1];
.tst.assert_approx["fullrank 1x1 norm=1";abs fr_11[0;0];1f;1e-14];
fr_int:.la.fullrank[(1 2;2 4;3 6);enlist[`r]!enlist 1i];
.tst.assert_equal["fullrank int A and int32 r=1i shape";.tst._shape fr_int;3 1];
.tst.assert_approx["fullrank int A r=1i U'U=I";(flip fr_int) mmu fr_int;enlist enlist 1f;1e-14];
.tst.assert_equal["fullrank explicit r=0N auto";.tst._shape .la.fullrank[(1 2;2 4;3 6);enlist[`r]!enlist 0N];3 1];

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
.tst.assert_throws["fullrank 0n r throws";{.la.fullrank[.la.eye 2;enlist[`r]!enlist 0n]}];

/=============================================================================
/ 8. .la.isestimable edge cases & validation
/=============================================================================
-1 "\nTesting .la.isestimable unit & validation:";
.tst.assert_equal["isestimable 1x1 nonzero";.la.isestimable[enlist 2f;enlist enlist 3f];1b];
.tst.assert_equal["isestimable zero contrast on zero design";.la.isestimable[0 0f;(0 0f;0 0f)];1b];
.tst.assert_equal["isestimable nonzero contrast on zero design";.la.isestimable[1 0f;(0 0f;0 0f)];0b];
.tst.assert_equal["isestimable int inputs";.la.isestimable[1 -1 0;(1 0 1;0 1 1;1 0 1)];1b];
.tst.assert_equal["isestimable 1D equals 1xP 2D";.la.isestimable[1 0 0;(1 0 1;0 1 1)];.la.isestimable[enlist 1 0 0;(1 0 1;0 1 1)]];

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
