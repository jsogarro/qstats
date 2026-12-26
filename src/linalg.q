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

/ @desc Determinant of a square finite matrix via LU decomposition with partial pivoting
/ @param mat:float[][] — non-empty square finite numeric matrix
/ @return float — determinant
.la.det:{[mat]
  A:.la._check_sq_finite[mat;"det";"mat must be a square matrix";0b];
  n:count A;
  if[n=1; :A[0;0]];
  rs:max each abs A;
  if[any 0f=rs; :0f];
  cs:max abs A;
  if[any 0f=cs; :0f];
  A1:A%rs; c1:max abs A1;
  A2:A%\:cs; r2:max each abs A2;
  $[(min c1)>=min r2;
    [if[any 0f=c1; :0f]; A:A1%\:c1; sc:rs,c1];
    [if[any 0f=r2; :0f]; A:A2%r2; sc:cs,r2]];
  sgn:1f;
  pivs:n#0f;
  k:0;
  while[k<n;
    col:abs A[;0];
    p:first idesc col;
    if[0f=col p; :0f];
    if[p<>0;
      tmp:A 0; A[0]:A p; A[p]:tmp;
      sgn:neg sgn];
    ak:A[0;0];
    pivs[k]:ak;
    m:count A;
    if[m>1;
      mult:(1_A[;0])%ak;
      tail:1_A 0;
      A:(1_A)[;1_til m]-mult*\:tail];
    k+:1];
  ps:prds sc,pivs;
  if[not all (abs ps) within 2.225074e-308 1e308;
    :(sgn*prd signum pivs)*exp (sum log sc)+sum log abs pivs];
  sgn*last ps
 };

/ @desc Solve linear system Ax = b
/ @param aa:float[][] — coefficient matrix A
/ @param bb:float[] — right-hand side vector b
/ @return float[] — solution vector x
.la.solve:{[aa;bb]
  / Use built-in inv: x = inv(A) mmu b
  (inv aa) mmu bb
 };

/ @desc Validate linear-algebra arguments and signal invalid_arg on violation
/ @param check:boolean — condition that must be true
/ @param msg:string — error message if check fails
.la.validate:{[check;msg]
  if[not check; '"invalid_arg: ",msg];
 };

/ True iff v is a 1-D numeric vector (typed 5h..9h or general list of numeric atoms, incl. empty).
.la._is_num_vec:{[v]
  t:type v;
  $[t in 5 6 7 8 9h; 1b; 0h=t; all (type each v) in -5 -6 -7 -8 -9h; 0b]
 };

/ True iff v (scalar, vector, or nested general list) contains any +-0Wh/+-0Wi/+-0W sentinel.
.la._has_int_inf:{[v]
  t:type v;
  $[-5h=t; 0Wh=abs v;
    -6h=t; 0Wi=abs v;
    -7h=t; 0W=abs v;
    5h=t; any 0Wh=abs v;
    6h=t; any 0Wi=abs v;
    7h=t; any 0W=abs v;
    0h=t; any .la._has_int_inf each v;
    0b]
 };

/ Validate non-empty rectangular 2-D finite numeric matrix and cast rows to float.
.la._check_rect_finite:{[A;msg]
  .la.validate[(0h=type A) and 0<count A;msg];
  n:count first A;
  .la.validate[(n>0) and all (.la._is_num_vec each A) and n=count each A;msg];
  .la.validate[not .la._has_int_inf A;"non-finite input"];
  M:"f"$A;
  r:raze M;
  .la.validate[not any (null r) or 0w=abs r;"non-finite input"];
  M
 };

/ Validate non-empty square 2-D finite numeric matrix and cast rows to float (signals invalid_arg).
.la._check_sq_invalid:{[A;msg]
  M:.la._check_rect_finite[A;msg];
  .la.validate[(count M)=count first M;msg];
  M
 };

/ Validate 1-D vector or 2-D matrix RHS matching row count m; returns (is2d; float_rhs).
.la._check_rhs:{[b;m]
  if[.la._is_num_vec b;
    .la.validate[m=count b;"b length must match rows of A"];
    .la.validate[not .la._has_int_inf b;"non-finite input"];
    bf:"f"$b;
    .la.validate[not any (null bf) or 0w=abs bf;"non-finite input"];
    :(0b;bf)];
  Bf:.la._check_rect_finite[b;"b must be a 1-D vector or 2-D matrix matching rows of A"];
  .la.validate[m=count Bf;"b rows must match rows of A"];
  (1b;Bf)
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
  if[not all (.la._is_num_vec each mat) and nn=count each mat;
    'prefix,": ",shape_msg];
  if[.la._has_int_inf mat; 'prefix,": non-finite input"];
  M:"f"$mat;
  r:raze M;
  if[any (null r) or 0w=abs r; 'prefix,": non-finite input"];
  M
 };

/ Scaled Euclidean norm (avoids intermediate overflow/underflow in sum x*x).
.la._norm2:{[x] m:max abs x; $[0f=m; 0f; m*sqrt sum (x%m)*(x%m)]};

/ Single-start power iteration on pre-scaled M; returns (converged; lam).
.la._power_run:{[M;v;maxiter;tol]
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

/ Shared cyclic Jacobi engine for symmetric square finite float matrix M (n >= 1).
/ Returns (unsorted_values; Vt) where rows of Vt are eigenvectors (empty when want_vecs=0b).
.la._jacobi_sym:{[M;want_vecs;err_prefix]
  nn:count M;
  if[nn=1; :(enlist M[0;0]; $[want_vecs; enlist enlist 1f; ()])];
  d0:.la.diag M;
  if[M~.la.diag_matrix d0; :(d0; $[want_vecs; .la.eye nn; ()])];
  s:max abs raze M;
  if[s=0f; :(nn#0f; $[want_vecs; .la.eye nn; ()])];
  M%:s;
  if[not .la.is_symmetric[M;1e-10]; 'err_prefix,": matrix must be symmetric"];
  M:0.5*M+flip M;
  rm:raze M;
  normA:sqrt sum rm*rm;
  tol:1e-12*normA;
  Vt:$[want_vecs; .la.eye nn; ()];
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
          M[;pp]:np; M[;qq]:nq;
          if[want_vecs;
            vp:Vt pp; vq:Vt qq;
            Vt[pp]:(cc*vp)-sn*vq;
            Vt[qq]:(sn*vp)+cc*vq]];
        qq+:1];
      pp+:1];
    off:off_norm[M;nn];
    sweep+:1];
  d:.la.diag M;
  if[(null off) or (off>=tol) or any null d; 'err_prefix,": did not converge"];
  (s*d; Vt)
 };

/ @desc Eigenvalues of a symmetric square finite matrix via cyclic Jacobi sweeps
/ @param A:float[][] — symmetric square finite matrix (n x n, or () for empty)
/ @return float[] — unsorted eigenvalues (`float$() for empty input)
.la.eigen_jacobi:{[A]
  M:.la._check_sq_finite[A;"eigen_jacobi";"A must be a symmetric square matrix";1b];
  if[0=count M; :`float$()];
  first .la._jacobi_sym[M;0b;"eigen_jacobi"]
 };

/ @desc Eigendecomposition of a symmetric square finite matrix via cyclic Jacobi
/ @param A:float[][] — symmetric square finite numeric matrix (n x n)
/ @return dict — `values (ascending float[]) and `vectors (n x n orthonormal columns)
.la.eigh:{[A]
  M:.la._check_sq_invalid[A;"A must be a non-empty symmetric square finite numeric matrix"];
  res:.la._jacobi_sym[M;1b;"invalid_arg"];
  vals:res 0;
  Vt:res 1;
  ord:iasc vals;
  `values`vectors!(vals ord; flip Vt ord)
 };

/=============================================================================
/ HOUSEHOLDER QR, TRIANGULAR SOLVES, CHOLESKY, SVD, LEAST SQUARES
/=============================================================================

/ Scale-invariant Householder reflector for vector x: returns (v; tau; diag_val).
/ Skips reflection (tau=0f) when subdiagonal entries are already zero.
.la._hh_vec:{[x]
  if[1>=count x; :(enlist 0f; 0f; $[0=count x; 0f; first x])];
  if[0f=.la._norm2 1_x; :(enlist 0f; 0f; first x)];
  mx:max abs x;
  xs:x%mx;
  nx:.la._norm2 xs;
  s:$[xs[0]>=0f; nx; neg nx];
  v:xs;
  v[0]:xs[0]+s;
  v2:sum v*v;
  if[0f=v2; :(enlist 0f; 0f; first x)];
  (v; 2f%v2; neg mx*s)
 };

/ Apply Householder reflector (v; tau) starting at index k to a column vector c.
.la._hh_apply_col:{[k;v;tau;c]
  if[0f=tau; :c];
  t:k _ c;
  (k#c),t-(tau*sum v*t)*v
 };

/ Accumulate first ncols columns of orthogonal Q (m x ncols) from Householder reflectors.
.la._hh_accum_q:{[m;ncols;vecs;taus]
  Q:{[ncols;i] r:ncols#0f; if[i<ncols; r[i]:1f]; r}[ncols;] each til m;
  k:(count taus)-1;
  while[k>=0;
    tau:taus k;
    if[(tau>0f) and k<ncols;
      v:vecs k;
      subQ:(k _ Q)[;k _ til ncols];
      w:tau*v mmu subQ;
      upd:subQ-v*\:w;
      Q:$[k=0; upd; (k#Q),((k#) each k _ Q),'upd]];
    k-:1];
  Q
 };

/ Shared unpivoted Householder QR for validated float matrix M (m x n).
.la._qr_householder:{[M;full]
  m:count M; n:count first M;
  kmax:m&n;
  R:M;
  vecs:();
  taus:`float$();
  k:0;
  while[k<kmax;
    h:.la._hh_vec (k _ R)[;k];
    v:h 0; tau:h 1; d:h 2;
    vecs,:enlist v;
    taus,:tau;
    if[tau>0f;
      colk:d,((m-k)-1)#0f;
      if[k<n-1;
        subR:(k _ R)[;(k+1)_til n];
        w:tau*v mmu subR;
        upd:subR-v*\:w;
        bot:$[k=0; colk,'upd; ((k#) each k _ R),'colk,'upd];
        R:(k#R),bot];
      if[k=n-1;
        bot:$[k=0; enlist each colk; ((k#) each k _ R),'enlist each colk];
        R:(k#R),bot]];
    k+:1];
  ncols:$[full; m; kmax];
  Q:.la._hh_accum_q[m;ncols;vecs;taus];
  `q`r!(Q; $[full; R; kmax#R])
 };

/ Column-normalized Householder QR with column pivoting (shared by .lm.fit and .diag.*).
/ For n x m matrix A, satisfies A[;perm] = (Q mmu R) mmu .la.diag_matrix (cmax*sn) perm.
.la._qr_piv:{[A]
  n:count A;
  if[0=n; :`Q`R`perm`norms`cmax`sn`rank!(();();`long$();`float$();`float$();`float$();0)];
  m:count first A;
  if[0=m; :`Q`R`perm`norms`cmax`sn`rank!(();();`long$();`float$();`float$();`float$();0)];
  At:flip "f"$A;
  cmax:max each abs At;
  sn:m#0f;
  nz:where cmax>0f;
  zero_qr:`Q`R`perm`norms`cmax`sn`rank!(();();`long$();cmax;cmax;sn;0);
  if[0=count nz; :zero_qr];
  As:At[nz]%cmax nz;
  sn_nz:.la._norm2 each As;
  sn[nz]:sn_nz;
  norms:cmax*sn;
  zero_qr:`Q`R`perm`norms`cmax`sn`rank!(();();`long$();norms;cmax;sn;0);
  C:{[a;as;s;nm] $[0w=nm; as%s; a%nm]}'[At nz;As;sn_nz;norms nz];
  perm:nz;
  pnz:count nz;
  kmax:n&pnz;
  vecs:();
  taus:`float$();
  tol:0f;
  k:0;
  done:0b;
  while[(k<kmax) and not done;
    rem_cols:k _' k _ C;
    cnorms:.la._norm2 each rem_cols;
    best:first idesc cnorms;
    bnorm:cnorms best;
    if[0=k; tol:((n|m)*1e-14)*bnorm];
    if[(0f=bnorm) or (k>0) and bnorm<=tol; done:1b];
    if[not done;
      if[best>0;
        j:k+best;
        tmp:C k; C[k]:C j; C[j]:tmp;
        tp:perm k; perm[k]:perm j; perm[j]:tp];
      h:.la._hh_vec k _ C k;
      v:h 0; tau:h 1; d:h 2;
      vecs,:enlist v;
      taus,:tau;
      C[k]:(k#C k),d,((n-1)-k)#0f;
      if[(tau>0f) and k<pnz-1;
        C:((k+1)#C),.la._hh_apply_col[k;v;tau;] each (k+1)_C];
      k+:1]];
  steps:count taus;
  if[0=steps; :zero_qr];
  rdiag:abs {[C;i] C[i;i]}[C;] each til steps;
  r:`long$sum rdiag>tol;
  if[0=r; :zero_qr];
  Q:.la._hh_accum_q[n;r;r#vecs;r#taus];
  R:flip (r#) each r#C;
  `Q`R`perm`norms`cmax`sn`rank!(Q;R;r#perm;norms;cmax;sn;r)
 };

/ @desc Thin Householder QR decomposition of A (m x n)
/ @param A:float[][] — non-empty 2-D finite numeric matrix
/ @return dict — `q (m x k) and `r (k x n) where k = m & n
.la.qr:{[A]
  .la._qr_householder[.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];0b]
 };

/ @desc Full Householder QR decomposition of A (m x n)
/ @param A:float[][] — non-empty 2-D finite numeric matrix
/ @return dict — `q (m x m orthogonal) and `r (m x n upper-trapezoidal)
.la.qr_full:{[A]
  .la._qr_householder[.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];1b]
 };

/ @desc Solve upper-triangular system R x = b by back-substitution
/ @param R:float[][] — non-empty square finite numeric matrix (reads upper triangle)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side
/ @return float[]|float[][] — solution x
.la.solve_tri:{[R;b]
  Rf:.la._check_sq_invalid[R;"R must be a non-empty square finite numeric matrix"];
  n:count Rf;
  .la.validate[all 0f<>.la.diag Rf;"R is singular (zero on diagonal)"];
  rhs:.la._check_rhs[b;n];
  is2d:rhs 0; bf:rhs 1;
  if[not is2d;
    x:n#0f;
    i:n-1;
    while[i>=0;
      s:$[i<n-1; sum Rf[i;j]*x j:(i+1)_til n; 0f];
      x[i]:(bf[i]-s)%Rf[i;i];
      i-:1];
    :x];
  k:count first bf;
  X:n#enlist k#0f;
  i:n-1;
  while[i>=0;
    s:$[i<n-1; Rf[i;j] mmu X j:(i+1)_til n; k#0f];
    X[i]:(bf[i]-s)%Rf[i;i];
    i-:1];
  X
 };

/ @desc Solve lower-triangular system L x = b by forward-substitution
/ @param L:float[][] — non-empty square finite numeric matrix (reads lower triangle)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side
/ @return float[]|float[][] — solution x
.la.solve_tri_lower:{[L;b]
  Lf:.la._check_sq_invalid[L;"L must be a non-empty square finite numeric matrix"];
  n:count Lf;
  .la.validate[all 0f<>.la.diag Lf;"L is singular (zero on diagonal)"];
  rhs:.la._check_rhs[b;n];
  is2d:rhs 0; bf:rhs 1;
  if[not is2d;
    x:n#0f;
    i:0;
    while[i<n;
      s:$[i>0; sum Lf[i;j]*x j:til i; 0f];
      x[i]:(bf[i]-s)%Lf[i;i];
      i+:1];
    :x];
  k:count first bf;
  X:n#enlist k#0f;
  i:0;
  while[i<n;
    s:$[i>0; Lf[i;j] mmu X j:til i; k#0f];
    X[i]:(bf[i]-s)%Lf[i;i];
    i+:1];
  X
 };

/ @desc Cholesky factorization A = L L' for symmetric positive-definite A
/ @param A:float[][] — non-empty square finite positive-definite matrix (reads lower triangle)
/ @return float[][] — lower-triangular factor L
.la.chol:{[A]
  M:.la._check_sq_invalid[A;"A must be a non-empty square finite numeric matrix"];
  n:count M;
  Lcols:();
  j:0;
  while[j<n;
    d:M[j;j];
    .la.validate[(not null d) and d>0f;"matrix is not positive definite"];
    ljj:sqrt d;
    if[j<n-1;
      idx:(j+1)_til n;
      col:M[idx;j]%ljj;
      Lcols,:enlist (j#0f),ljj,col;
      upd:M[idx;idx]-col*\:col;
      M:((j+1)#M),(((j+1)#) each (j+1)_M),'upd];
    if[j=n-1;
      Lcols,:enlist (j#0f),ljj];
    j+:1];
  flip Lcols
 };

/ @desc Log-determinant of a symmetric positive-definite matrix via Cholesky
/ @param A:float[][] — non-empty square finite positive-definite matrix
/ @return float — 2 * sum log diag(chol(A))
.la.logdet:{[A]
  2f*sum log .la.diag .la.chol A
 };

/ @desc Thin singular value decomposition A = U diag(s) V' via QR + one-sided Jacobi
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @return dict — `u (m x k), `s (descending length-k float[]), `v (n x k), k = m & n
.la.svd:{[A]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  m:count Af; n:count first Af;
  if[m<n;
    st:.la.svd flip Af;
    :`u`s`v!(st`v; st`s; st`u)];
  if[n=1;
    col:Af[;0];
    nrm:.la._norm2 col;
    if[0f=nrm; :`u`s`v!(enlist each 1f,(m-1)#0f; enlist 0f; enlist enlist 1f)];
    :`u`s`v!(enlist each col%nrm; enlist nrm; enlist enlist 1f)];
  sc:max abs raze Af;
  if[0f=sc;
    U0:{[n;i] r:n#0f; if[i<n; r[i]:1f]; r}[n;] each til m;
    :`u`s`v!(U0; n#0f; .la.eye n)];
  As:Af%sc;
  qr:.la._qr_householder[As;0b];
  Q:qr`q; R:qr`r;
  B:flip R;
  Vt:.la.eye n;
  ord0:idesc .la._norm2 each B;
  B:B ord0; Vt:Vt ord0;
  tol:1e-15;
  sweep:0;
  converged:0b;
  while[(sweep<100) and not converged;
    maxc:0f;
    rotated:0b;
    pp:0;
    while[pp<n-1;
      qq:pp+1;
      while[qq<n;
        bp:B pp; bq:B qq;
        np:.la._norm2 bp; nq:.la._norm2 bq;
        if[(np>0f) and nq>0f;
          cpq:sum (bp%np)*bq%nq;
          ac:abs cpq;
          if[ac>maxc; maxc:ac];
          if[ac>tol;
            r1:nq%np; r2:np%nq;
            tau:$[(0w=r1) or 0w=r2; $[nq>=np; 0w; -0w]; (r1-r2)%2f*cpq];
            tt:$[0w=abs tau; 0f;
                 1e150<abs tau; 0.5%tau;
                 tau>=0f; 1f%tau+sqrt 1f+tau*tau;
                 -1f%(neg tau)+sqrt 1f+tau*tau];
            if[0f<>tt;
              rotated:1b;
              cc:1f%sqrt 1f+tt*tt;
              sn:tt*cc;
              B[pp]:(cc*bp)-sn*bq;
              B[qq]:(sn*bp)+cc*bq;
              vp:Vt pp; vq:Vt qq;
              Vt[pp]:(cc*vp)-sn*vq;
              Vt[qq]:(sn*vp)+cc*vq]]];
        qq+:1];
      pp+:1];
    if[(maxc<=tol) or not rotated; converged:1b];
    sweep+:1];
  svals:.la._norm2 each B;
  ord:idesc svals;
  svals:svals ord; B:B ord; Vt:Vt ord;
  smax:first svals;
  Ur:();
  j:0;
  while[j<n;
    sj:svals j;
    w:$[sj>0f; B[j]%sj; n#0f];
    if[(j>0) and sj<=1e-12*smax;
      p:0; while[p<2; k:0; while[k<j; w-:(sum w*Ur k)*Ur k; k+:1]; p+:1]];
    nw:.la._norm2 w;
    if[nw<=1e-10;
      best_w:n#0f; best_n:-1f;
      ei:0;
      while[ei<n;
        cand:n#0f; cand[ei]:1f;
        p:0; while[p<2; k:0; while[k<j; cand-:(sum cand*Ur k)*Ur k; k+:1]; p+:1];
        cn:.la._norm2 cand;
        if[cn>best_n; best_n:cn; best_w:cand];
        ei+:1];
      w:best_w; nw:best_n];
    Ur,:enlist w%nw;
    j+:1];
  `u`s`v!(Q mmu flip Ur; sc*svals; flip Vt)
 };

/ @desc Rank-aware minimum-norm least squares min ||A x - b||_2 with explicit rcond cutoff
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side (m rows)
/ @param rcond:float — relative singular-value cutoff (>= 0, or 0n for max(m,n)*eps)
/ @return dict — `x (solution), `rank (effective long rank), `sv (descending singular values)
.la.lstsq_rcond:{[A;b;rcond]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  m:count Af; n:count first Af;
  rhs:.la._check_rhs[b;m];
  is2d:rhs 0; bf:rhs 1;
  .la.validate[(0>type rcond) and (abs type rcond) within 5 9h;"rcond must be a numeric scalar or 0n"];
  rc:$[null rcond;
    (m|n)*2.220446049250313e-16;
    [.la.validate[(not .la._has_int_inf rcond) and (rcond>=0f) and rcond<0w;"rcond must be finite and non-negative"];
     "f"$rcond]];
  sd:.la.svd Af;
  U:sd`u; svals:sd`s; V:sd`v;
  rk:`long$sum svals>rc*first svals;
  x:$[rk=0;
    $[is2d; n#enlist (count first bf)#0f; n#0f];
    [uk:(rk#) each U; vk:(rk#) each V; sk:rk#svals;
     vk mmu (((flip uk) mmu bf)%sk)]];
  `x`rank`sv!(x; rk; svals)
 };

/ @desc Rank-aware minimum-norm least squares with default cutoff max(m,n)*eps
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side (m rows)
/ @return dict — `x (solution), `rank (long), `sv (descending singular values)
.la.lstsq:{[A;b]
  .la.lstsq_rcond[A;b;0n]
 };

/ @desc Moore-Penrose pseudoinverse via thin SVD (cutoff max(m,n)*eps*max sv)
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @return float[][] — n x m pseudoinverse matrix
.la.pinv:{[A]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  m:count Af; n:count first Af;
  sd:.la.svd Af;
  U:sd`u; svals:sd`s; V:sd`v;
  rk:`long$sum svals>(m|n)*2.220446049250313e-16*first svals;
  if[rk=0; :n#enlist m#0f];
  uk:(rk#) each U; vk:(rk#) each V; sk:rk#svals;
  vk mmu ((flip uk)%sk)
 };

/ @desc Numerical matrix rank via thin SVD (cutoff max(m,n)*eps*max sv)
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @return long — numerical rank
.la.rank:{[A]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  svals:(.la.svd Af)`s;
  `long$sum svals>((count Af)|count first Af)*2.220446049250313e-16*first svals
 };
