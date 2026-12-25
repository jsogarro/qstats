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

/ @desc Power iteration: dominant eigenvalue (largest in magnitude, with sign) of A.
/ Uses the Rayleigh quotient v^T A v so negative dominant eigenvalues keep their sign.
.la.power_iter:{[A;maxiter;tol]
  Af:"f"$A;
  n:count Af;
  v:`float$1+til n;
  v%:sqrt sum v*v;
  lam:0f;
  i:0;
  while[i<maxiter;
    vn:Af mmu v;
    nrm:sqrt sum vn*vn;
    if[nrm=0f; :0f];
    lam_new:sum v*vn;
    vn%:nrm;
    if[(i>0) and tol>abs lam_new-lam; i:maxiter];
    lam:lam_new;
    v:vn;
    i+:1];
  lam
 };

/ @desc 2-norm condition number: sigma_max / sigma_min.
/ Computed via power iteration on M = A^T A (whose eigenvalues are the squared
/ singular values of A): sigma_max = sqrt(lambda_max(M)),
/ sigma_min = sqrt(1 / lambda_max(M^-1)).
/ Returns 0w when M is singular (inv M yields nulls/infinities, M is zero, or
/ numerical indefiniteness gives non-positive lambda_max(M^-1)). For exact
/ singular matrices such as ((1;1);(1;1)), q's inv returns nulls directly so
/ cond returns 0w (numpy.linalg.cond's SVD returns inf or ~1/eps depending on
/ rounding).
/ @param mat:float[][] — square input matrix
/ @return float — 2-norm condition number (0w if singular)
.la.cond:{[mat]
  A:"f"$mat;
  M:(flip A) mmu A;
  lam_max:.la.power_iter[M;500;1e-14];
  if[(null lam_max) or lam_max<=0f; :0w];
  Minv:"f"$inv M;
  r:raze Minv;
  if[any (null r) or 0w=abs r; :0w];
  lam_max_inv:.la.power_iter[Minv;500;1e-14];
  if[(null lam_max_inv) or lam_max_inv<=0f; :0w];
  sqrt lam_max*lam_max_inv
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

/ @desc Eigenvalues of a symmetric matrix via cyclic Jacobi sweeps
/ @param A:float[][] — symmetric matrix (n x n)
/ @return float[] — eigenvalues (unsorted)
/ Sweeps all upper-triangle pairs with Givens rotations until the off-diagonal
/ Frobenius norm falls below 1e-12 * ||A||_F; signals if maxsweeps is exceeded.
.la.eigen_jacobi:{[A]
  nn:count A;
  if[nn=0; :`float$()];
  M:"f"$A;
  r:raze M;
  if[any (null r) or 0w=abs r; '"eigen_jacobi: non-finite input"];
  if[nn=1; :enlist M[0;0]];
  normA:sqrt sum r*r;
  if[normA=0f; :nn#0f];
  tol:1e-12*normA;
  off_norm:{[M;nn]
    u:raze {[M;nn;p] M[p;(p+1)_til nn]}[M;nn;] each til nn-1;
    $[any null u; 0n; sqrt 2f*sum u*u]
   };
  maxsweeps:100;
  sweep:0;
  off:off_norm[M;nn];
  while[(sweep<maxsweeps) and (null off) or off>=tol;
    pp:0;
    while[pp<nn-1;
      qq:pp+1;
      while[qq<nn;
        apq:M[pp;qq];
        if[0f<>abs apq;
          app:M[pp;pp]; aqq:M[qq;qq];
          tau:(aqq-app)%2f*apq;
          tt:$[tau>=0f; 1f%tau+sqrt 1f+tau*tau; -1f%(neg tau)+sqrt 1f+tau*tau];
          cc:1f%sqrt 1f+tt*tt;
          sn:tt*cc;
          M[pp;pp]:app-tt*apq;
          M[qq;qq]:aqq+tt*apq;
          M[pp;qq]:0f; M[qq;pp]:0f;
          ii:0;
          while[ii<nn;
            if[(ii<>pp) and ii<>qq;
              mip:M[ii;pp]; miq:M[ii;qq];
              M[ii;pp]:(cc*mip)-sn*miq; M[pp;ii]:M[ii;pp];
              M[ii;qq]:(sn*mip)+cc*miq; M[qq;ii]:M[ii;qq]];
            ii+:1]];
        qq+:1];
      pp+:1];
    off:off_norm[M;nn];
    sweep+:1];
  d:.la.diag M;
  if[(null off) or (off>=tol) or any null d; '"eigen_jacobi: did not converge"];
  d
 };
