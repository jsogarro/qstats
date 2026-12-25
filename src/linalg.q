/ linalg.q — Linear Algebra Utilities for qstats
/ qstats: Statistical Testing & Diagnostics for Q/kdb+
/ License: MIT
/ Namespace: .la

/ @desc Extract diagonal of a matrix
/ @param mat:float[][] — input matrix
/ @return float[] — diagonal elements
.la.diag:{[mat]
  n:count mat;
  result:n#0f;
  i:0;
  while[i<n;
    result[i]:mat[i;i];
    i+:1;
  ];
  result
 };

/ @desc Create diagonal matrix from vector
/ @param vec:float[] — diagonal elements
/ @return float[][] — diagonal matrix
.la.diag_matrix:{[vec]
  n:count vec;
  mat:n#enlist n#0f;
  i:0;
  while[i<n;
    mat[i;i]:vec i;
    i+:1;
  ];
  mat
 };

/ @desc Trace of a matrix (sum of diagonal)
/ @param mat:float[][] — input matrix
/ @return float — trace
.la.trace:{[mat]
  sum .la.diag mat
 };

/ @desc Determinant of a matrix
/ @param mat:float[][] — input matrix
/ @return float — determinant
.la.det:{[mat]
  / Use prd over diagonal of upper triangular matrix from QR or LU decomposition
  / For simplicity, use inv and recover det from product formula
  / det(A) = 1/det(inv(A))
  / But this is numerically unstable. Better approach: use eigenvalues
  / For small matrices, use cofactor expansion
  n:count mat;
  /
  / Base cases
  if[n=1;:first first mat];
  if[n=2;:(mat[0;0]*mat[1;1]) - mat[0;1]*mat[1;0]];
  /
  / For larger matrices, use LU-like approach via inv
  / Since q doesn't have built-in LU, use formula: det(A) * det(inv(A)) = 1
  / So det(A) = 1 / det(inv(A))
  / But this is circular. Instead, use eigenvalue product or numerical method.
  /
  / Simple approach: use inv to get inverse, then compute det via trace of log
  / Actually, we can use the identity: det(A) = prd(eigenvalues)
  / But q doesn't have eig. Let's use a numerical trick:
  / det(A) can be approximated by prd diag of upper triangular from QR
  /
  / For now, use recursive cofactor expansion (slow but correct)
  d:0f;
  j:0;
  while[j<n;
    / Cofactor expansion along first row
    / det(A) = sum_j (-1)^j * A[0,j] * det(minor(A,0,j))
    idx:(til n) where not (til n)=j;
    minor:(1_mat)[;idx];
    cofactor:mat[0;j] * .la.det minor;
    d+:$[0=j mod 2;cofactor;neg cofactor];
    j+:1;
  ];
  d
 };

/ @desc Solve linear system Ax = b
/ @param aa:float[][] — coefficient matrix A
/ @param bb:float[] — right-hand side vector b
/ @return float[] — solution vector x
.la.solve:{[aa;bb]
  / Use built-in inv: x = inv(A) mmu b
  (inv aa) mmu bb
 };

/ @desc Validate that mat is a square finite numeric matrix and cast rows to float.
/ Rejects atoms, 1-D vectors, non-numeric rows (chars, symbols, booleans),
/ ragged/rectangular shapes, and null or infinite entries before floating-point cast.
/ @param mat:any — candidate matrix
/ @param prefix:string — caller signal prefix (e.g. "cond", "power_iter")
/ @param shape_msg:string — error detail for shape/type failures
/ @param allow_empty:boolean — 1b to return () on empty input, 0b to signal
/ @return float[][] — validated float matrix (or () when empty and allowed)
.la._check_sq_finite:{[mat;prefix;shape_msg;allow_empty]
  if[0h<>type mat; 'prefix,": ",shape_msg];
  nn:count mat;
  if[nn=0;
    if[not allow_empty; 'prefix,": empty matrix"];
    :()];
  is_num_row:{[r]
    t:type r;
    (t in 5 6 7 8 9h) or (0h=t) and all (type each r) in -5 -6 -7 -8 -9h
   };
  if[not all (is_num_row each mat) and nn=count each mat;
    'prefix,": ",shape_msg];
  has_int_inf:{[r]
    t:type r;
    $[5h=t; any 0Wh=abs r;
      6h=t; any 0Wi=abs r;
      7h=t; any 0W=abs r;
      0h=t; any {[x] tx:type x; $[-5h=tx; 0Wh=abs x; -6h=tx; 0Wi=abs x; -7h=tx; 0W=abs x; 0b]} each r;
      0b]
   };
  if[any has_int_inf each mat; 'prefix,": non-finite input"];
  M:"f"$mat;
  r:raze M;
  if[any (null r) or 0w=abs r; 'prefix,": non-finite input"];
  M
 };

/ Scaled Euclidean norm (avoids intermediate overflow/underflow in sum x*x).
.la._norm2:{[x] m:max abs x; $[0f=m; 0f; m*sqrt sum (x%m)*(x%m)]};

/ Single-start power iteration on pre-scaled M; returns (converged; lam).
.la._power_run:{[M;v;maxiter;tol]
  nn:count M;
  vn0:.la._norm2 v;
  if[vn0=0f; :(0b;0f)];
  v%:vn0;
  lam:0f;
  conv:0b;
  i:0;
  while[i<maxiter;
    vn:M mmu v;
    nrm:.la._norm2 vn;
    if[nrm=0f; :(1b;0f)];
    lam_new:sum v*vn;
    res:.la._norm2 vn-lam_new*v;
    vn%:nrm;
    if[(i>0) and (res<=tol*nrm) and (abs lam_new-lam)<=tol*1f|abs lam_new;
      conv:1b; lam:lam_new; i:maxiter];
    if[not conv; lam:lam_new; v:vn; i+:1]];
  (conv;lam)
 };

/ @desc Power iteration: dominant eigenvalue (largest in magnitude, with sign) of A.
/ Requires a square finite matrix with a strictly dominant real eigenvalue
/ (|lambda_1| > |lambda_2|). Uses the Rayleigh quotient v^T A v so negative
/ dominant eigenvalues keep their sign; returns 0f on empty input and returns
/ the final iterate without signaling on non-convergence.
/ @param A:float[][] — square finite numeric matrix (or () for empty)
/ @param maxiter:long — positive finite iteration cap (int or long)
/ @param tol:float — finite non-negative convergence tolerance
/ @return float — dominant eigenvalue (0f for empty or zero matrix)
.la.power_iter:{[A;maxiter;tol]
  if[not (type maxiter) in -6 -7h;
    '"power_iter: maxiter must be a positive finite integer"];
  if[not (maxiter>0) and (not maxiter~0W) and not maxiter~0Wi;
    '"power_iter: maxiter must be a positive finite integer"];
  if[not (type tol) in -5 -6 -7 -8 -9h;
    '"power_iter: tol must be a finite non-negative number"];
  if[not (not tol~0W) and (not tol~0Wi) and (not tol~0Wh) and (tol>=0f) and tol<0w;
    '"power_iter: tol must be a finite non-negative number"];
  Af:.la._check_sq_finite[A;"power_iter";"A must be a square matrix";1b];
  nn:count Af;
  if[nn=0; :0f];
  s:max abs raze Af;
  if[s=0f; :0f];
  M:Af%s;
  v0:sin 1f+1.6180339887498949*til nn;
  v1:cos 2f+2.718281828459045*til nn;
  if[0f=.la._norm2 M mmu v0;
    v0:(sin 2f+2.718281828459045*til nn) mmu M;
    if[0f=.la._norm2 v0; v0:M first idesc .la._norm2 each M]];
  r0:.la._power_run[M;v0;maxiter;tol];
  r1:.la._power_run[M;v1;maxiter;tol];
  best:$[r0[0] and r1 0; $[abs[r1 1]>abs r0 1; r1 1; r0 1];
         r0 0; r0 1;
         r1 0; r1 1;
         $[abs[r1 1]>abs r0 1; r1 1; r0 1]];
  s*best
 };

/ @desc 2-norm condition number: sigma_max / sigma_min.
/ Handles exact diagonal matrices directly; otherwise scale-normalizes A by
/ max|A|, inverts A directly (avoiding squaring kappa(A) via A^T A),
/ scale-normalizes B = A^-1 / max|A^-1|, and extracts the top eigenvalue of
/ A^T A and B^T B via .la.eigen_jacobi (or multi-start power iteration with
/ Jacobi fallback for n > 64). Returns 0w when A is singular or zero.
/ @param mat:float[][] — non-empty square finite input matrix
/ @return float — 2-norm condition number (0w if singular)
.la.cond:{[mat]
  A:.la._check_sq_finite[mat;"cond";"mat must be a square matrix";0b];
  d:abs .la.diag A;
  if[A~.la.diag_matrix .la.diag A; :$[0f=min d; 0w; (max d)%min d]];
  s:max abs raze A;
  if[s=0f; :0w];
  A%:s;
  Ainv:"f"$inv A;
  r:raze Ainv;
  if[any (null r) or 0w=abs r; :0w];
  sinv:max abs r;
  if[sinv=0f; :0w];
  B:Ainv%sinv;
  top_eig:{[G]
    if[64>=count G; :max .la.eigen_jacobi G];
    sg:max abs raze G;
    if[sg=0f; :0f];
    Gs:G%sg;
    n:count Gs;
    p0:.la._power_run[Gs;sin 1f+1.6180339887498949*til n;2000;1e-14];
    p1:.la._power_run[Gs;cos 2f+2.718281828459045*til n;2000;1e-14];
    $[p0[0] and p1 0; sg*(p0 1)|p1 1; max .la.eigen_jacobi G]
   };
  lam1:top_eig (flip A) mmu A;
  lam2:top_eig (flip B) mmu B;
  if[(null lam1) or (lam1<=0f) or (null lam2) or lam2<=0f; :0w];
  sinv*sqrt lam1*lam2
 };

/ @desc Cross-product X'X (efficiently)
/ @param xx:float[][] — input matrix X
/ @return float[][] — X'X
.la.crossprod:{[xx]
  (flip xx) mmu xx
 };

/ @desc Outer product of two vectors
/ @param xx:float[] — first vector
/ @param yy:float[] — second vector
/ @return float[][] — outer product matrix x*y'
.la.outer:{[xx;yy]
  xx*\:yy
 };

/ @desc Identity matrix
/ @param nn:long — matrix dimension
/ @return float[][] — n×n identity matrix
.la.eye:{[nn]
  .la.diag_matrix nn#1f
 };

/ @desc Check if matrix is symmetric
/ @param mat:float[][] — input matrix
/ @param tol:float — tolerance for symmetry check
/ @return boolean — 1b if symmetric, 0b otherwise
.la.is_symmetric:{[mat;tol]
  diff:mat - flip mat;
  all raze (abs diff)<=tol
 };

/ @desc Eigenvalues of a symmetric square finite matrix via cyclic Jacobi sweeps
/ @param A:float[][] — symmetric square finite matrix (n x n, or () for empty)
/ @return float[] — unsorted eigenvalues (`float$() for empty input)
/ Checks symmetry at relative tolerance 1e-10 on A / max|A| and sweeps all
/ upper-triangle pairs with Givens rotations until the off-diagonal Frobenius
/ norm falls below 1e-12 * ||A||_F; signals on invalid input or if maxsweeps
/ (100) is exceeded.
.la.eigen_jacobi:{[A]
  M:.la._check_sq_finite[A;"eigen_jacobi";"A must be a symmetric square matrix";1b];
  nn:count M;
  if[nn=0; :`float$()];
  if[nn=1; :enlist M[0;0]];
  d0:.la.diag M;
  if[M~.la.diag_matrix d0; :d0];
  s:max abs raze M;
  if[s=0f; :nn#0f];
  M%:s;
  if[not .la.is_symmetric[M;1e-10]; '"eigen_jacobi: matrix must be symmetric"];
  M:0.5*M+flip M;
  rm:raze M;
  normA:sqrt sum rm*rm;
  tol:1e-12*normA;
  off_norm:{[M;nn]
    u:raze {[M;nn;p] M[p;(p+1)_til nn]}[M;nn;] each til nn-1;
    $[any null u; 0n; sqrt 2f*sum u*u]
   };
  maxsweeps:100;
  sweep:0;
  off:off_norm[M;nn];
  while[(sweep<maxsweeps) and off>=tol;
    pp:0;
    while[pp<nn-1;
      qq:pp+1;
      while[qq<nn;
        apq:M[pp;qq];
        if[0f<>abs apq;
          app:M[pp;pp]; aqq:M[qq;qq];
          tau:(aqq-app)%2f*apq;
          tt:$[1e150<abs tau; 0.5%tau;
               tau>=0f; 1f%tau+sqrt 1f+tau*tau;
               -1f%(neg tau)+sqrt 1f+tau*tau];
          cc:1f%sqrt 1f+tt*tt;
          sn:tt*cc;
          rp:M pp; rq:M qq;
          np:(cc*rp)-sn*rq;
          nq:(sn*rp)+cc*rq;
          np[pp]:app-tt*apq; np[qq]:0f;
          nq[qq]:aqq+tt*apq; nq[pp]:0f;
          M[pp]:np; M[qq]:nq;
          M[;pp]:np; M[;qq]:nq];
        qq+:1];
      pp+:1];
    off:off_norm[M;nn];
    sweep+:1];
  d:.la.diag M;
  if[(null off) or (off>=tol) or any null d; '"eigen_jacobi: did not converge"];
  s*d
 };
