/ test_linalg.q — Unit tests for linear algebra utilities
/ Compare against numpy reference values

-1 "\n--- Linear Algebra Unit Tests ---";

/ Load reference data
ref:.j.k raze read0 `:tests/reference/linalg.json;

/ Test matrix 4x4
-1 "\nTesting 4x4 matrix operations:";
mat4x4_data:ref`matrix_4x4;
mat4x4:mat4x4_data`A;
diag_expected:mat4x4_data`diag;
trace_expected:mat4x4_data`trace;
det_expected:mat4x4_data`det;
cond_expected:mat4x4_data`cond;

/ Test diag extraction
diag_actual:.la.diag mat4x4;
.tst.assert_approx["diag(A)";diag_actual;diag_expected;1e-10];

/ Test trace
trace_actual:.la.trace mat4x4;
.tst.assert_approx["trace(A)";trace_actual;trace_expected;1e-10];

/ Test determinant
det_actual:.la.det mat4x4;
.tst.assert_approx["det(A)";det_actual;det_expected;1e-10];
det_cases:ref`det_cases;
{[c]
  nm:c`name;
  M:c`A;
  ex:`float$c`det;
  got:.la.det M;
  scale:1f|abs ex;
  .tst.assert_approx["det(",nm,") rel_err";(abs got-ex)%scale;0f;1e-10]
 } each det_cases;
det20_case:first det_cases where "det_20x20"~/:det_cases`name;
det20_t0:.z.p;
det20_val:.la.det det20_case`A;
det20_ms:(`long$.z.p-det20_t0)%1e6;
.tst.assert["det(20x20) polynomial time (<200ms)";(det20_ms<200f) and not null det20_val];
.tst.assert_approx["det(int 2x2)";.la.det ((1;2);(3;4));-2f;1e-12];
.tst.assert_approx["det(int 3x3)";.la.det ((1;2;3);(0;4;5);(1;0;6));22f;1e-12];
.tst.assert_approx["det(3x3 row-swap)";.la.det (0 2 0f;3 4 0f;0 0 5f);-30f;1e-12];
.tst.assert_equal["det(3x3 zero row)";.la.det (0 0 0f;1 2 3f;4 5 6f);0f];
.tst.assert_equal["det(3x3 zero column)";.la.det (0 1 2f;0 3 4f;0 5 6f);0f];
.tst.assert_equal["det(large 2x2 finite overflow)";.la.det (1e200 2e200f;3e200 4e200f);-0w];
.tst.assert_equal["det(large 2x2 singular)";.la.det (1e200 1e200f;1e200 1e200f);0f];
.tst.assert_approx["det(near-DBL_MAX 3x3)";.la.det (1e308 -1e308 0f;1e-154 1e-154 0f;0 0 1e-154);2f;1e-12];
.tst.assert_approx["det(near-DBL_MAX 4x4 elimination)";.la.det (9.5e307 -9.5e307 0 0f;9.5e307 9.5e307 0 0f;0 0 3e-308 0f;0 0 0 3e-308);16.245;1e-12];
.tst.assert_approx["det(diag(1e100,1e-100,2))";.la.det (1e100 0 0f;0 1e-100 0f;0 0 2f);2f;1e-12];
.tst.assert_approx["det(subnormal-prefix 4x4)";.la.det .la.diag_matrix 1.3e-161 1.3e-161 1e200 1e122f;1.69;1e-12];
.tst.assert_approx["det(4x4 overflow negative)";.la.det (1e200 0 0 0f;0 1e200 0 0f;0 0 1e-200 0f;0 0 0 -2e-200);-2f;1e-12];
.tst.assert_approx["det(4x4 underflow negative)";.la.det (1e-200 0 0 0f;0 1e-200 0 0f;0 0 1e200 0f;0 0 0 -2e200);-2f;1e-12];
.tst.assert_approx["det(2x2 column equilibration)";.la.det (1e-200 1e200;1e-200 -1e200);-2f;1e-12];
.tst.assert_approx["det(3x3 column+row equilibration)";.la.det (1e-200 1e200 0f;1e-200 -1e200 0f;0 0 3f);-6f;1e-12];
.tst.assert_equal["det(3x3 true overflow)";.la.det .la.diag_matrix 1e200 1e200 1e200f;0w];
.tst.assert_equal["det(3x3 true underflow)";.la.det .la.diag_matrix 1e-200 1e-200 1e-200f;0f];
.tst.assert["det empty signals";@[{.la.det x;0b};();{x~"det: empty matrix"}]];
.tst.assert["det rectangular signals";@[{.la.det x;0b};(1 2 3f;4 5 6f);{x~"det: mat must be a square matrix"}]];
.tst.assert["det 1-D vector signals";@[{.la.det x;0b};1 2 3f;{x~"det: mat must be a square matrix"}]];
.tst.assert["det atom signals";@[{.la.det x;0b};5f;{x~"det: mat must be a square matrix"}]];
.tst.assert["det non-finite 0n signals";@[{.la.det x;0b};(1 0n;0 1f);{x~"det: non-finite input"}]];
.tst.assert["det non-finite 0w signals";@[{.la.det x;0b};(1f,0w;0 1f);{x~"det: non-finite input"}]];
.tst.assert["det non-finite 0W signals";@[{.la.det x;0b};((0W;0);(0;1));{x~"det: non-finite input"}]];
.tst.assert["det non-finite -0W signals";@[{.la.det x;0b};((-0W;0);(0;1));{x~"det: non-finite input"}]];
.tst.assert["det non-finite 0Wi signals";@[{.la.det x;0b};((0Wi;0i);(0i;1i));{x~"det: non-finite input"}]];
.tst.assert["det non-finite 0Wh signals";@[{.la.det x;0b};((0Wh;0h);(0h;1h));{x~"det: non-finite input"}]];
.tst.assert["det mixed 0h 0W signals";@[{.la.det x;0b};((1f;0W);(0f;1f));{x~"det: non-finite input"}]];
.tst.assert["det mixed 0h 0Wi signals";@[{.la.det x;0b};((1f;0Wi);(0f;1f));{x~"det: non-finite input"}]];
.tst.assert["det mixed 0h 0Wh signals";@[{.la.det x;0b};((1f;0Wh);(0f;1f));{x~"det: non-finite input"}]];

/ Test inverse fixture (exercises matrix_4x4.inv reference)
inv_expected:mat4x4_data`inv;
inv_actual:inv mat4x4;
.tst.assert_approx["inv(A)";raze inv_actual;raze inv_expected;1e-10];

/ Test condition number
cond_actual:.la.cond mat4x4;
.tst.assert_approx["cond(A)";cond_actual;cond_expected;1e-6];
.tst.assert_equal["cond((1 1;1 1) floats) singular";.la.cond (1 1f;1 1f);0w];
.tst.assert_equal["cond((1 1;1 1) ints) singular";.la.cond ((1;1);(1;1));0w];
.tst.assert_equal["cond((1 2;2 4)) singular";.la.cond (1 2f;2 4f);0w];
.tst.assert_equal["cond((1 2 3;4 5 6;7 8 9)) singular 3x3";.la.cond (1 2 3f;4 5 6f;7 8 9f);0w];
.tst.assert_equal["cond((0 0;0 0)) zero";.la.cond (0 0f;0 0f);0w];
.tst.assert_equal["cond((1 0;0 0)) rank-1";.la.cond (1 0f;0 0f);0w];
.tst.assert_approx["cond(eye 3)";.la.cond .la.eye 3;1f;1e-12];
.tst.assert_approx["cond(diag(10,2))";.la.cond (10 0f;0 2f);5f;1e-10];
.tst.assert_approx["cond((1 2;0 1)) asymmetric";.la.cond (1 2f;0 1f);3f+2f*sqrt 2f;1e-10];
.tst.assert_approx["cond((1 1;0 1)) asymmetric";.la.cond (1 1f;0 1f);(3f+sqrt 5f)%2f;1e-10];
.tst.assert_approx["cond((20 -10;1 2)) asymmetric 2x2";.la.cond (20 -10f;1 2f);10f;1e-10];
.tst.assert_approx["cond((8.2 -3.6;-3.6 2.8)) symmetric 2x2";.la.cond (8.2 -3.6f;-3.6 2.8f);10f;1e-10];
.tst.assert_approx["cond(scale 1e-8)";.la.cond (2e-8 0f;0 1e-8);2f;1e-10];
.tst.assert_approx["cond(scale 1e30)";.la.cond (2e30 0f;0 1e30);2f;1e-10];
.tst.assert_approx["cond(scale 1e80)";.la.cond (2e80 0f;0 1e80);2f;1e-10];
.tst.assert_approx["cond(scale 1e160)";.la.cond (2e160 0f;0 1e160);2f;1e-10];
.tst.assert_approx["cond(scale 1e-165)";.la.cond (2e-165 0f;0 1e-165);2f;1e-10];
.tst.assert_approx["cond(eye 33)";.la.cond .la.eye 33;1f;1e-10];
.tst.assert_approx["cond(diag 33x33)";.la.cond .la.diag_matrix 10f,32#1f;10f;1e-10];
.tst.assert_approx["cond(diag(1,1e-20)) rel_err";(abs (.la.cond (1 0f;0 1e-20))-1e20)%1e20;0f;1e-12];
.tst.assert_approx["cond(diag(1,1e-100)) rel_err";(abs (.la.cond (1 0f;0 1e-100))-1e100)%1e100;0f;1e-12];
.tst.assert_approx["cond(clustered 33x33 diag)";.la.cond .la.diag_matrix 1f,0.9999f,(29#0.5f),0.10001f,0.1f;10f;1e-10];
v33_c:sin 1f+1.6180339887498949*til 33;
u33_c:(v33_c[1],neg v33_c 0),31#0f;
A33_orth:(.la.eye 33)+(u33_c*\:/:u33_c)%sum u33_c*u33_c;
.tst.assert_approx["cond(33x33 orthogonal to v0)";.la.cond A33_orth;2f;1e-10];
A33_cl:(.la.diag_matrix 1.0001f,32#1f)+0.00001*(u33_c*\:/:u33_c)%sum u33_c*u33_c;
.tst.assert_approx["cond(33x33 non-diag clustered)";.la.cond A33_cl;1.0001;1e-5];
.tst.assert_approx["cond(diag(1,1e-8)) rel_err";(abs (.la.cond (1 0f;0 1e-8))-1e8)%1e8;0f;1e-10];
hilb6:{[n;i] 1f%1+i+til n}[6;] each til 6;
.tst.assert_approx["cond(hilb 6) rel_err";(abs (.la.cond hilb6)-14951058.642254734)%14951058.642254734;0f;1e-6];
.tst.assert_approx["cond(clustered (1,0.999,0.1))";.la.cond (1 0 0f;0 0.999 0f;0 0 0.1);10f;1e-10];
.tst.assert_approx["cond(mixed numeric rows)";.la.cond ((1;2f);(2f;3));(sqrt[5f]+2f)%sqrt[5f]-2f;1e-10];
.tst.assert["cond non-finite signals";@[{.la.cond x;0b};(1 0n;0 1f);{x~"cond: non-finite input"}]];
.tst.assert["cond 0W signals non-finite";@[{.la.cond x;0b};((0W;0);(0;0W));{x~"cond: non-finite input"}]];
.tst.assert["cond -0W signals non-finite";@[{.la.cond x;0b};((-0W;0);(0;1));{x~"cond: non-finite input"}]];
.tst.assert["cond 0Wi signals non-finite";@[{.la.cond x;0b};((0Wi;0i);(0i;1i));{x~"cond: non-finite input"}]];
.tst.assert["cond 0Wh signals non-finite";@[{.la.cond x;0b};((0Wh;0h);(0h;1h));{x~"cond: non-finite input"}]];
.tst.assert["cond mixed-row 0W signals non-finite";@[{.la.cond x;0b};((0W;0f);(0f;1f));{x~"cond: non-finite input"}]];
.tst.assert["cond 1-D vector signals";@[{.la.cond x;0b};1 2 3f;{x~"cond: mat must be a square matrix"}]];
.tst.assert["cond empty signals";@[{.la.cond x;0b};();{x~"cond: empty matrix"}]];
.tst.assert["cond rectangular signals";@[{.la.cond x;0b};(1 0 0f;0 1 0f);{x~"cond: mat must be a square matrix"}]];
.tst.assert["cond char matrix signals";@[{.la.cond x;0b};("ab";"cd");{x~"cond: mat must be a square matrix"}]];
.tst.assert["cond symbol atom signals";@[{.la.cond x;0b};`a;{x~"cond: mat must be a square matrix"}]];

/ Test solve 3x3
-1 "\nTesting solve 3x3:";
solve_data:ref`solve_3x3;
solve_a:solve_data`A;
solve_b:solve_data`b;
solve_x_expected:solve_data`x;
solve_x_actual:.la.solve[solve_a;solve_b];
.tst.assert_approx["solve(A,b)";solve_x_actual;solve_x_expected;1e-10];

/ Test crossprod
-1 "\nTesting crossprod:";
test_x:(2 3f;4 5f;6 7f);
crossprod_actual:.la.crossprod test_x;
crossprod_expected:(flip test_x) mmu test_x;
.tst.assert_equal["crossprod(X)";crossprod_actual;crossprod_expected];

/ Test eye
-1 "\nTesting eye:";
eye3:.la.eye 3;
eye3_expected:(1 0 0f;0 1 0f;0 0 1f);
.tst.assert_equal["eye(3)";eye3;eye3_expected];

/ Test is_symmetric
-1 "\nTesting is_symmetric:";
sym_mat:(1 2 3f;2 4 5f;3 5 6f);
nonsym_mat:(1 2 3f;4 5 6f;7 8 9f);
.tst.assert["is_symmetric(symmetric)";.la.is_symmetric[sym_mat;1e-10]];
.tst.assert["is_symmetric(non-symmetric)";not .la.is_symmetric[nonsym_mat;1e-10]];

/ Test outer product
-1 "\nTesting outer:";
outer_x:1 2 3f;
outer_y:4 5f;
outer_actual:.la.outer[outer_x;outer_y];
outer_expected:(4 5f;8 10f;12 15f);
.tst.assert_equal["outer([1,2,3],[4,5])";outer_actual;outer_expected];

/ Test diag_matrix
-1 "\nTesting diag_matrix:";
diag_vec:1 2 3f;
diag_mat_actual:.la.diag_matrix diag_vec;
diag_mat_expected:(1 0 0f;0 2 0f;0 0 3f);
.tst.assert_equal["diag_matrix([1,2,3])";diag_mat_actual;diag_mat_expected];

/ Test eigen_jacobi against numpy.linalg.eigvalsh
-1 "\nTesting eigen_jacobi:";
eig_cases:ref`eigen_jacobi;
{[c]
  actual:asc .la.eigen_jacobi c`A;
  expected:`float$c`eigenvalues;
  err:$[(count actual)<>count expected;0w;any null actual;0n;max abs actual-expected];
  .tst.assert_approx["eigen_jacobi(",c[`name],") max_err";err;0f;1e-10]
 } each eig_cases;
eig2:asc .la.eigen_jacobi ((3;1);(1;1));
.tst.assert_approx["eigen_jacobi(2x2 ints)[0]";eig2 0;2f-sqrt 2f;1e-12];
.tst.assert_approx["eigen_jacobi(2x2 ints)[1]";eig2 1;2f+sqrt 2f;1e-12];
.tst.assert_equal["eigen_jacobi(empty)";.la.eigen_jacobi ();`float$()];
.tst.assert_equal["eigen_jacobi(1x1)";.la.eigen_jacobi enlist enlist 7f;enlist 7f];
.tst.assert_equal["eigen_jacobi(zero 2x2)";asc .la.eigen_jacobi (0 0f;0 0f);0 0f];
.tst.assert_equal["eigen_jacobi(diag(-3,5,-3))";asc .la.eigen_jacobi (-3 0 0f;0 5 0f;0 0 -3f);-3 -3 5f];
.tst.assert_equal["eigen_jacobi(diag(1e200,1e-200))";asc .la.eigen_jacobi (1e200 0f;0 1e-200);1e-200 1e200];
eig_big:asc .la.eigen_jacobi (1.5e154 1e153;1e153 1.5e154);
.tst.assert_approx["eigen_jacobi(1e154 scale) rel_err";(abs eig_big-1.4e154 1.6e154)%1.4e154 1.6e154;0 0f;1e-12];
eig_tiny:asc .la.eigen_jacobi (2e-165 1e-165;1e-165 2e-165);
.tst.assert_approx["eigen_jacobi(1e-165 scale) rel_err";(abs eig_tiny-1e-165 3e-165)%1e-165 3e-165;0 0f;1e-12];
.tst.assert_approx["eigen_jacobi(large tau overflow guard)";asc .la.eigen_jacobi (1f,1e-200,0.5f;1e-200,3f,0f;0.5f,0f,2f);0.7928932188134525 2.2071067811865475 3f;1e-12];
.tst.assert_approx["eigen_jacobi(3x3 block-diagonal)";asc .la.eigen_jacobi (2 1 0f;1 2 0f;0 0 5f);1 3 5f;1e-12];
.tst.assert_approx["eigen_jacobi(near-symmetric 1e-11)";asc .la.eigen_jacobi (2 1f;(1f+1e-11),2f);1 3f;1e-10];
.tst.assert_approx["eigen_jacobi(mixed numeric rows)";asc .la.eigen_jacobi ((1;2f);(2f;3));(2f-sqrt 5f;2f+sqrt 5f);1e-12];
.tst.assert["eigen_jacobi 0n signals non-finite";@[{.la.eigen_jacobi x;0b};(1 0n;0n 1f);{x~"eigen_jacobi: non-finite input"}]];
.tst.assert["eigen_jacobi 0w signals non-finite";@[{.la.eigen_jacobi x;0b};(1f,0w;0w,1f);{x~"eigen_jacobi: non-finite input"}]];
.tst.assert["eigen_jacobi 0W signals non-finite";@[{.la.eigen_jacobi x;0b};((0W;0);(0;0W));{x~"eigen_jacobi: non-finite input"}]];
.tst.assert["eigen_jacobi -0W signals non-finite";@[{.la.eigen_jacobi x;0b};((-0W;0);(0;1));{x~"eigen_jacobi: non-finite input"}]];
.tst.assert["eigen_jacobi 0Wi signals non-finite";@[{.la.eigen_jacobi x;0b};((0Wi;0i);(0i;1i));{x~"eigen_jacobi: non-finite input"}]];
.tst.assert["eigen_jacobi 0Wh signals non-finite";@[{.la.eigen_jacobi x;0b};((0Wh;0h);(0h;1h));{x~"eigen_jacobi: non-finite input"}]];
.tst.assert["eigen_jacobi 1-D vector signals";@[{.la.eigen_jacobi x;0b};1 2 3f;{x~"eigen_jacobi: A must be a symmetric square matrix"}]];
.tst.assert["eigen_jacobi rectangular 2x3 signals";@[{.la.eigen_jacobi x;0b};(1 2 3f;4 5 6f);{x~"eigen_jacobi: A must be a symmetric square matrix"}]];
.tst.assert["eigen_jacobi asymmetric signals";@[{.la.eigen_jacobi x;0b};(1 4f;0 2f);{x~"eigen_jacobi: matrix must be symmetric"}]];
.tst.assert["eigen_jacobi atom signals";@[{.la.eigen_jacobi x;0b};5f;{x~"eigen_jacobi: A must be a symmetric square matrix"}]];
.tst.assert["eigen_jacobi char matrix signals";@[{.la.eigen_jacobi x;0b};("ab";"cd");{x~"eigen_jacobi: A must be a symmetric square matrix"}]];
.tst.assert["eigen_jacobi symbol atom signals";@[{.la.eigen_jacobi x;0b};`a;{x~"eigen_jacobi: A must be a symmetric square matrix"}]];

/ Test power_iter (Rayleigh quotient preserves eigenvalue sign)
-1 "\nTesting power_iter:";
.tst.assert_approx["power_iter((-3 0;0 1) floats)";.la.power_iter[(-3 0f;0 1f);500;1e-12];-3f;1e-10];
.tst.assert_approx["power_iter((-3 0;0 1) ints)";.la.power_iter[((-3;0);(0;1));500;1e-12];-3f;1e-10];
.tst.assert_approx["power_iter((-4 0;0 1))";.la.power_iter[(-4 0f;0 1f);500;1e-12];-4f;1e-10];
.tst.assert_approx["power_iter((5 0;0 -2))";.la.power_iter[(5 0f;0 -2f);500;1e-12];5f;1e-10];
.tst.assert_approx["power_iter((-5 1;1 -2))";.la.power_iter[(-5 1f;1 -2f);500;1e-12];(-7f-sqrt 13f)%2f;1e-10];
.tst.assert_approx["power_iter(zero 2x2)";.la.power_iter[(0 0f;0 0f);500;1e-12];0f;1e-12];
.tst.assert_equal["power_iter(empty)";.la.power_iter[();500;1e-12];0f];
.tst.assert_approx["power_iter((4 -2;-2 1)) orthogonal to [1..n]";.la.power_iter[(4 -2f;-2 1f);500;1e-12];5f;1e-10];
.tst.assert_approx["power_iter((401 -198;-198 104)) orthogonal to [1..n]";.la.power_iter[(401 -198f;-198 104f);500;1e-14];500f;1e-10];
.tst.assert_approx["power_iter((-19 12;12 -1)) orthogonal to [1..n]";.la.power_iter[(-19 12f;12 -1f);500;1e-12];-25f;1e-10];
u_orth:(sin 1f+1.6180339887498949;neg sin 1f);
.tst.assert_approx["power_iter(zero-projection recovery)";.la.power_iter[u_orth*\:/:u_orth;200;1e-12];sum u_orth*u_orth;1e-12];
A2_orth:(.la.eye 2)+(u_orth*\:/:u_orth)%sum u_orth*u_orth;
.tst.assert_approx["power_iter(orth to dominant eigenspace)";.la.power_iter[A2_orth;500;1e-12];2f;1e-10];
v5_p:sin 1f+1.6180339887498949*til 5;
A5_nilp:((v5_p 1;neg v5_p 0;0f;0f;0f);5#0f;(0f;0f;0f;8f*v5_p 4;-8f*v5_p 3);5#0f;5#0f);
.tst.assert_approx["power_iter(nilpotent block recovery)";.la.power_iter[A5_nilp;500;1e-12];v5_p 1;1e-10];
.tst.assert_approx["power_iter((1e-200 1;0 0) scaled norm2) rel_err";(abs (.la.power_iter[(1e-200 1f;0 0f);500;1e-12])-1e-200)%1e-200;0f;1e-10];
.tst.assert_approx["power_iter((3 2;0 1) asymmetric)";.la.power_iter[(3 2f;0 1f);500;1e-12];3f;1e-10];
.tst.assert_equal["power_iter((0 1;0 0) nilpotent)";.la.power_iter[(0 1f;0 0f);500;1e-12];0f];
pi_nc:.la.power_iter[(1 0f;0 -1f);50;1e-12];
.tst.assert["power_iter((1 0;0 -1) non-convergent finite)";(-9h=type pi_nc) and (not null pi_nc) and 0w>abs pi_nc];
.tst.assert_approx["power_iter(int maxiter=100i)";.la.power_iter[(5 0f;0 1f);100i;1e-12];5f;1e-10];
.tst.assert_approx["power_iter(tol=0f)";.la.power_iter[(5 0f;0 1f);100;0f];5f;1e-10];
.tst.assert_approx["power_iter(1x1 negative)";.la.power_iter[enlist enlist -7f;500;1e-12];-7f;1e-12];
.tst.assert_approx["power_iter(scale 1e-13) rel_err";(abs .la.power_iter[(2e-13 0f;0 1e-13);500;1e-12]-2e-13)%2e-13;0f;1e-10];
.tst.assert_approx["power_iter(scale 1e160) rel_err";(abs .la.power_iter[(2e160 0f;0 1e160);500;1e-12]-2e160)%2e160;0f;1e-10];
.tst.assert_approx["power_iter(scale 1e-165) rel_err";(abs .la.power_iter[(2e-165 0f;0 1e-165);500;1e-12]-2e-165)%2e-165;0f;1e-10];
.tst.assert["power_iter non-finite signals";@[{.la.power_iter[x;500;1e-12];0b};(1 0n;0 1f);{x~"power_iter: non-finite input"}]];
.tst.assert["power_iter 0W signals non-finite";@[{.la.power_iter[x;500;1e-12];0b};((0W;0);(0;0W));{x~"power_iter: non-finite input"}]];
.tst.assert["power_iter -0W signals non-finite";@[{.la.power_iter[x;500;1e-12];0b};((-0W;0);(0;1));{x~"power_iter: non-finite input"}]];
.tst.assert["power_iter 0Wi signals non-finite";@[{.la.power_iter[x;500;1e-12];0b};((0Wi;0i);(0i;1i));{x~"power_iter: non-finite input"}]];
.tst.assert["power_iter 0Wh signals non-finite";@[{.la.power_iter[x;500;1e-12];0b};((0Wh;0h);(0h;1h));{x~"power_iter: non-finite input"}]];
.tst.assert["power_iter 1-D vector signals";@[{.la.power_iter[x;500;1e-12];0b};1 2 3f;{x~"power_iter: A must be a square matrix"}]];
.tst.assert["power_iter non-square signals";@[{.la.power_iter[x;500;1e-12];0b};(1 2 3f;4 5 6f);{x~"power_iter: A must be a square matrix"}]];
.tst.assert["power_iter char matrix signals";@[{.la.power_iter[x;500;1e-12];0b};("ab";"cd");{x~"power_iter: A must be a square matrix"}]];
.tst.assert["power_iter symbol atom signals";@[{.la.power_iter[x;500;1e-12];0b};`a;{x~"power_iter: A must be a square matrix"}]];
.tst.assert["power_iter maxiter=0 signals";@[{.la.power_iter[(3 0f;0 1f);x;1e-12];0b};0;{x like "power_iter: maxiter*"}]];
.tst.assert["power_iter maxiter=0W signals";@[{.la.power_iter[(3 0f;0 1f);x;1e-12];0b};0W;{x like "power_iter: maxiter*"}]];
.tst.assert["power_iter maxiter=0Wi signals";@[{.la.power_iter[(3 0f;0 1f);x;1e-12];0b};0Wi;{x like "power_iter: maxiter*"}]];
.tst.assert["power_iter maxiter=sym signals";@[{.la.power_iter[(3 0f;0 1f);x;1e-12];0b};`a;{x like "power_iter: maxiter*"}]];
.tst.assert["power_iter maxiter=vec signals";@[{.la.power_iter[(3 0f;0 1f);x;1e-12];0b};10 20;{x like "power_iter: maxiter*"}]];
.tst.assert["power_iter maxiter=empty signals";@[{.la.power_iter[(3 0f;0 1f);x;1e-12];0b};();{x like "power_iter: maxiter*"}]];
.tst.assert["power_iter tol=-1f signals";@[{.la.power_iter[(3 0f;0 1f);500;x];0b};-1f;{x like "power_iter: tol*"}]];
.tst.assert["power_iter tol=0nf signals";@[{.la.power_iter[(3 0f;0 1f);500;x];0b};0nf;{x like "power_iter: tol*"}]];
.tst.assert["power_iter tol=0w signals";@[{.la.power_iter[(3 0f;0 1f);500;x];0b};0w;{x like "power_iter: tol*"}]];
.tst.assert["power_iter tol=sym signals";@[{.la.power_iter[(3 0f;0 1f);500;x];0b};`a;{x like "power_iter: tol*"}]];
.tst.assert["power_iter tol=vec signals";@[{.la.power_iter[(3 0f;0 1f);500;x];0b};1e-12 1e-12;{x like "power_iter: tol*"}]];
.tst.assert["power_iter tol=empty signals";@[{.la.power_iter[(3 0f;0 1f);500;x];0b};();{x like "power_iter: tol*"}]];
