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

.la._EPS:2.220446049250313e-16;
.la._DBL_MIN:2.2250738585072014e-308;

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

/ Validate 2-D finite numeric matrix (square or rectangular) and cast rows to float.
.la._check_mat_finite:{[A;prefix;shape_msg;require_sq;allow_empty]
  if[0h<>type A; 'prefix,": ",shape_msg];
  m:count A;
  if[m=0;
    if[not allow_empty; 'prefix,": ",$[prefix~"invalid_arg"; shape_msg; "empty matrix"]];
    :()];
  n:$[require_sq; m; count first A];
  if[(n=0) or not all (.la._is_num_vec each A) and n=count each A;
    'prefix,": ",shape_msg];
  if[.la._has_int_inf A; 'prefix,": non-finite input"];
  M:"f"$A;
  r:raze M;
  if[any (null r) or 0w=abs r; 'prefix,": non-finite input"];
  M
 };

/ Validate non-empty rectangular 2-D finite numeric matrix and cast rows to float.
.la._check_rect_finite:{[A;msg]
  .la._check_mat_finite[A;"invalid_arg";msg;0b;0b]
 };

/ Validate non-empty square 2-D finite numeric matrix and cast rows to float (signals invalid_arg).
.la._check_sq_invalid:{[A;msg]
  .la._check_mat_finite[A;"invalid_arg";msg;1b;0b]
 };

/ Cast an already-verified 1-D numeric vector to finite float.
.la._cast_vec_finite:{[v]
  .la.validate[not .la._has_int_inf v;"non-finite input"];
  vf:"f"$v;
  .la.validate[not any (null vf) or 0w=abs vf;"non-finite input"];
  vf
 };

/ Validate 1-D finite numeric vector and cast to float.
.la._check_vec_finite:{[v;msg]
  .la.validate[.la._is_num_vec v;msg];
  .la._cast_vec_finite v
 };

/ Validate 1-D vector or 2-D matrix RHS matching row count m; returns (is2d; float_rhs).
.la._check_rhs:{[b;m;nm]
  if[.la._is_num_vec b;
    .la.validate[m=count b;"b length must match rows of ",nm];
    :(0b;.la._cast_vec_finite b)];
  Bf:.la._check_rect_finite[b;"b must be a 1-D vector or 2-D matrix matching rows of ",nm];
  .la.validate[m=count Bf;"b rows must match rows of ",nm];
  (1b;Bf)
 };

/ Validate finite non-negative numeric scalar (accepts 0n -> def when allow_null=1b).
.la._check_nonneg:{[v;nm;allow_null;def]
  .la.validate[(0>type v) and (abs type v) within 5 9h;nm," must be a numeric scalar",$[allow_null;" or 0n";""]];
  if[allow_null and v~0n; :def];
  .la.validate[(not null v) and (not .la._has_int_inf v) and (v>=0f) and v<0w;nm," must be finite and non-negative",$[allow_null;" (or float 0n for default)";""]];
  "f"$v
 };

/ @desc Validate that mat is a square finite numeric matrix and cast rows to float.
/ @param mat:any — candidate matrix
/ @param prefix:string — caller signal prefix (e.g. "cond", "power_iter")
/ @param shape_msg:string — error detail for shape/type failures
/ @param allow_empty:boolean — 1b to return () on empty input, 0b to signal
/ @return float[][] — validated float matrix (or () when empty and allowed)
.la._check_sq_finite:{[mat;prefix;shape_msg;allow_empty]
  .la._check_mat_finite[mat;prefix;shape_msg;1b;allow_empty]
 };

/ Scaled Euclidean norm (avoids intermediate overflow/underflow in sum x*x).
.la._norm2:{[x]
  m:max abs x;
  $[0f=m; 0f;
    (9h=type x) and m within 1e-100 1e145; sqrt x mmu x;
    [y:x%m; m*sqrt y mmu y]]
 };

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

/ @desc 2-norm condition number: sigma_max / sigma_min via .la.svd.
/ Handles monomial (exact diagonal and row/column-permuted diagonal) matrices directly
/ (0w only if a row or column is all zero); otherwise delegates to values-only .la._svd_raw
/ and returns 0w when sigma_min <= n * eps * sigma_max.
/ @param mat:float[][] — non-empty square finite input matrix
/ @return float — 2-norm condition number (0w if singular)
.la.cond:{[mat]
  A:.la._check_sq_finite[mat;"cond";"mat must be a square matrix";0b];
  nz:0f<>A;
  rs:sum each nz;
  if[any 0=rs; :0w];
  cs:sum nz;
  if[any 0=cs; :0w];
  if[(all 1=rs) and all 1=cs;
    ra:abs raze A;
    v:ra where raze nz;
    :(max v)%min v];
  s:(.la._svd_raw[A;0b])`s;
  $[(0f=last s) or 0f>=(last s)-((count A)*.la._EPS)*first s; 0w; (first s)%last s]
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

/ Rutishauser tangent and Givens (t; c; s) from cot(2*theta) = tau.
.la._jacobi_cs:{[tau]
  tt:$[1e150<abs tau; 0.5%tau;
       tau>=0f; 1f%tau+sqrt 1f+tau*tau;
       -1f%(neg tau)+sqrt 1f+tau*tau];
  cc:1f%sqrt 1f+tt*tt;
  (tt; cc; tt*cc)
 };

/ Pairwise relative symmetry check on scaled matrix M (overflow-safe).
.la._is_sym_rel:{[M;tol]
  Mt:flip M;
  all raze (abs M-Mt)<=tol*(abs M)|abs Mt
 };

/ Shared cyclic Jacobi engine for symmetric square finite float matrix M (n >= 1).
/ Returns (unsorted_values; Vt) where rows of Vt are eigenvectors (empty when want_vecs=0b).
.la._jacobi_sym:{[M;want_vecs;sym_prefix;conv_prefix]
  nn:count M;
  if[nn=1; :(enlist M[0;0]; $[want_vecs; enlist enlist 1f; ()])];
  d0:.la.diag M;
  if[M~.la.diag_matrix d0; :(d0; $[want_vecs; .la.eye nn; ()])];
  s:max abs raze M;
  M%:s;
  if[not .la._is_sym_rel[M;1e-10]; 'sym_prefix,": matrix must be symmetric"];
  M:0.5*M+flip M;
  Vt:$[want_vecs; .la.eye nn; ()];
  maxsweeps:100;
  sweep:0;
  rotated:1b;
  while[(sweep<maxsweeps) and rotated;
    rotated:0b;
    pp:0;
    while[pp<nn-1;
      qq:pp+1;
      while[qq<nn;
        apq:M[pp;qq];
        if[0f<>abs apq;
          app:M[pp;pp]; aqq:M[qq;qq];
          lim:.la._EPS*(sqrt abs app)*sqrt abs aqq;
          if[0f<(abs apq)-lim;
            cs:.la._jacobi_cs (aqq-app)%2f*apq;
            tt:cs 0; cc:cs 1; sn:cs 2;
            if[0f<>tt;
              rotated:1b;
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
                Vt[qq]:(sn*vp)+cc*vq]]]];
        qq+:1];
      pp+:1];
    sweep+:1];
  d:.la.diag M;
  if[rotated or any null d; 'conv_prefix,": did not converge"];
  (s*d; Vt)
 };

/ @desc Eigenvalues of a symmetric square finite matrix via cyclic Jacobi sweeps
/ @param A:float[][] — symmetric square finite matrix (n x n, or () for empty)
/ @return float[] — ascending eigenvalues (`float$() for empty input)
.la.eigen_jacobi:{[A]
  M:.la._check_sq_finite[A;"eigen_jacobi";"A must be a symmetric square matrix";1b];
  if[0=count M; :`float$()];
  asc first .la._jacobi_sym[M;0b;"eigen_jacobi";"eigen_jacobi"]
 };

/ @desc Eigendecomposition of a symmetric square finite matrix via cyclic Jacobi
/ @param A:float[][] — symmetric square finite numeric matrix (n x n)
/ @return dict — `values (ascending float[]) and `vectors (n x n orthonormal columns)
.la.eigh:{[A]
  M:.la._check_sq_invalid[A;"A must be a non-empty symmetric square finite numeric matrix"];
  res:.la._jacobi_sym[M;1b;"invalid_arg";"eigh"];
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
  (v; 2f%v2; neg mx*s)
 };

/ Rectangular m x n truncated identity matrix (1f on main diagonal, 0f elsewhere).
.la._eye_rect:{[m;n] {[n;i] r:n#0f; if[i<n; r[i]:1f]; r}[n;] each til m};

/ Accumulate first ncols columns of orthogonal Q (m x ncols) from Householder reflectors.
.la._hh_accum_q:{[m;ncols;vecs;taus]
  Q:.la._eye_rect[m;ncols];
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

/ Shared unpivoted Householder QR for validated float matrix M (m x n) with column equilibration.
.la._qr_householder:{[M;full;want_q]
  m:count M; n:count first M;
  kmax:m&n;
  ncols:$[full; m; kmax];
  cs:max abs M;
  if[all 0f=cs;
    :`q`r!($[want_q; .la._eye_rect[m;ncols]; ()]; ncols#enlist n#0f)];
  cs_safe:?[0f=cs; 1f; cs];
  R:M%\:cs_safe;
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
  Q:$[want_q; .la._hh_accum_q[m;ncols;vecs;taus]; ()];
  `q`r!(Q; ($[full; R; kmax#R])*\:cs_safe)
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
        rem:(k+1)_C;
        sub:k _' rem;
        w:tau*sub mmu v;
        C:((k+1)#C),((k#') rem),'sub-w*\:v];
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
  .la._qr_householder[.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];0b;1b]
 };

/ @desc Full Householder QR decomposition of A (m x n)
/ @param A:float[][] — non-empty 2-D finite numeric matrix
/ @return dict — `q (m x m orthogonal) and `r (m x n upper-trapezoidal)
.la.qr_full:{[A]
  .la._qr_householder[.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];1b;1b]
 };

/ Shared triangular solver for upper (is_lower=0b) or lower (is_lower=1b) square matrix T.
/ Row-scales each active equation to prevent intermediate overflow/underflow before dividing by T[i;i].
.la._solve_tri:{[T;b;is_lower;nm]
  Tf:.la._check_sq_invalid[T;nm," must be a non-empty square finite numeric matrix"];
  n:count Tf;
  .la.validate[all 0f<>.la.diag Tf;nm," is singular (zero on diagonal)"];
  rhs:.la._check_rhs[b;n;nm];
  is2d:rhs 0; bf:rhs 1;
  ord:$[is_lower; til n; reverse til n];
  if[not is2d;
    x:n#0f;
    k:0;
    while[k<n;
      i:ord k;
      j:$[is_lower; til i; (i+1)_til n];
      if[0=count j; x[i]:bf[i]%Tf[i;i]];
      if[0<count j;
        d:max abs Tf[i;i,j];
        ti:Tf[i;i]%d;
        s:sum (Tf[i;j]%d)*x j;
        bs:bf[i]%d;
        x[i]:$[(0w>abs bs) and (0f=bf[i]) or 0f<>bs; (bs-s)%ti; (bf[i]%Tf[i;i])-s%ti]];
      k+:1];
    :x];
  m2:count first bf;
  X:n#enlist m2#0f;
  k:0;
  while[k<n;
    i:ord k;
    j:$[is_lower; til i; (i+1)_til n];
    if[0=count j; X[i]:bf[i]%Tf[i;i]];
    if[0<count j;
      d:max abs Tf[i;i,j];
      ti:Tf[i;i]%d;
      s:(Tf[i;j]%d) mmu X j;
      bs:bf[i]%d;
      X[i]:{[bi;bsi;si;tii;di] $[(0w>abs bsi) and (0f=bi) or 0f<>bsi; (bsi-si)%tii; (bi%di)-si%tii]}'[bf i;bs;s;m2#ti;m2#Tf[i;i]]];
    k+:1];
  X
 };

/ @desc Solve upper-triangular system R x = b by back-substitution
/ @param R:float[][] — non-empty square finite numeric matrix (reads upper triangle)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side
/ @return float[]|float[][] — solution x
.la.solve_tri:{[R;b]
  .la._solve_tri[R;b;0b;"R"]
 };

/ @desc Solve lower-triangular system L x = b by forward-substitution
/ @param L:float[][] — non-empty square finite numeric matrix (reads lower triangle)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side
/ @return float[]|float[][] — solution x
.la.solve_tri_lower:{[L;b]
  .la._solve_tri[L;b;1b;"L"]
 };

/ @desc Cholesky factorization A = L L' for symmetric positive-definite A
/ @param A:float[][] — non-empty symmetric square finite positive-definite matrix
/ @return float[][] — lower-triangular factor L
.la.chol:{[A]
  M:.la._check_sq_invalid[A;"A must be a non-empty square finite numeric matrix"];
  n:count M;
  d0:.la.diag M;
  .la.validate[all 0f<d0;"matrix is not positive definite"];
  .la.validate[.la._is_sym_rel[M;1e-10];"matrix must be symmetric"];
  if[not all raze 0f=M-flip M; M:@'[(0.5*M)+0.5*flip M;til n;:;d0]];
  d:sqrt d0;
  / Scale symmetrically via M/(d*d') when normal; fall back to min/max d division below DBL_MIN.
  p:d*\:d;
  Ms:$[all raze (p>=.la._DBL_MIN) and p<0w; M%p; (M%d &\: d)%d |\: d];
  .la.validate[not any (null raze Ms) or 0w=abs raze Ms;"matrix is not positive definite"];
  Lcols:();
  j:0;
  while[j<n;
    pv:Ms[0;0];
    .la.validate[(not null pv) and pv>0f;"matrix is not positive definite"];
    ljj:sqrt pv;
    if[j<n-1;
      col:(1_Ms 0)%ljj;
      Lcols,:enlist (j#0f),ljj,col;
      Ms:(1_'1_Ms)-col*\:col];
    if[j=n-1;
      Lcols,:enlist (j#0f),ljj];
    j+:1];
  d*flip Lcols
 };

/ @desc Log-determinant of a symmetric positive-definite matrix via Cholesky
/ @param A:float[][] — non-empty symmetric square finite positive-definite matrix
/ @return float — 2 * sum log diag(chol(A))
.la.logdet:{[A]
  2f*sum log .la.diag .la.chol A
 };

/ Orthogonalize vector w against orthonormal rows of Ur (1 or 2 passes of CGS).
.la._cgs_orth:{[Ur;w;passes]
  w-:(Ur mmu w) mmu Ur;
  if[passes>1; w-:(Ur mmu w) mmu Ur];
  w
 };

/ Complete orthonormal left singular rows Ur (n x n) from orthogonalized B rows and svals.
.la._svd_complete_u:{[B;svals]
  n:count svals;
  smax:first svals;
  Ur:();
  j:0;
  while[j<n;
    sj:svals j;
    w:$[sj>0f; B[j]%sj; n#0f];
    if[j>0; w:.la._cgs_orth[Ur;w;$[sj<=1e-12*smax; 2; 1]]];
    nw:.la._norm2 w;
    if[nw<=1e-10;
      ei:$[j=0; 0; first iasc sum Ur*Ur];
      w:n#0f; w[ei]:1f;
      if[j>0; w:.la._cgs_orth[Ur;w;2]];
      nw:.la._norm2 w];
    Ur,:enlist w%nw;
    j+:1];
  Ur
 };

/ Multiscale downscale factor: power-of-2 >= 4*m is mantissa-exact and keeps |sub mmu v| <= 0.5*mxp.
.la._scale_factor:{[m;mxp;mnp]
  $[mxp<1e-290; mxp; 1f<(mxp%1e307)*4f*"f"$m; $[mnp>1e10; mxp; 2f xexp ceiling 2 xlog 4f*"f"$m]; 1f]
 };

/ Internal thin SVD on validated float matrix Af returning unscaled svals and scale.
/ When want_vecs=0b, skips Q accumulation, Vt updates, and U completion for rank/cond queries.
.la._svd_raw:{[Af;want_vecs]
  m:count Af; n:count first Af;
  if[m<n;
    st:.la._svd_raw[flip Af;want_vecs];
    :`u`s`v`scale!(st`v; st`s; st`u; st`scale)];
  cm:max abs Af;
  pos:cm where cm>0f;
  if[0=count pos;
    :`u`s`v`scale!($[want_vecs; .la._eye_rect[m;n]; ()]; n#0f; $[want_vecs; .la.eye n; ()]; 0f)];
  mxp:max pos; mnp:min pos;
  if[n=1;
    cs:Af[;0]%mxp;
    ns:.la._norm2 cs;
    :`u`s`v`scale!($[want_vecs; enlist each cs%ns; ()]; enlist ns; $[want_vecs; enlist enlist 1f; ()]; mxp)];
  sc:.la._scale_factor[m;mxp;mnp];
  As:$[1f=sc; Af; Af%sc];
  qr:.la._qr_householder[As;0b;want_vecs];
  Q:qr`q; R:qr`r;
  B:flip R;
  Vt:$[want_vecs; .la.eye n; ()];
  nrms:.la._norm2 each B;
  ord0:idesc nrms;
  B:B ord0; nrms:nrms ord0;
  if[want_vecs; Vt:Vt ord0];
  tol:(n*.la._EPS)|1e-15;
  sweep:0;
  maxc:0f;
  converged:0b;
  while[(sweep<100) and not converged;
    maxc:0f;
    rotated:0b;
    pp:0;
    while[pp<n-1;
      qq:pp+1;
      while[qq<n;
        np:nrms pp; nq:nrms qq;
        if[(np>0f) and nq>0f;
          bp:B pp; bq:B qq;
          cpq:$[(1e-150>np&nq) or 1e150<np|nq; (bp%np) mmu bq%nq; (bp mmu bq)%np*nq];
          ac:abs cpq;
          if[ac>tol;
            mn:np&nq; mx:np|nq; qr0:mn%mx;
            / Subnormal norms lose mantissa bits below DBL_MIN; cap scaled pair tolerance at 0.5.
            ptol:0.5&tol*1f|.la._DBL_MIN%mn;
            if[ac>ptol;
              $[(qr0<1e-150) and .la._DBL_MIN>abs cpq*qr0;
                $[nq>=np;
                  [bpn:np*((bp%np)-cpq*bq%nq);
                   if[not all 0f=bpn-bp; if[ac>maxc; maxc:ac]; rotated:1b; B[pp]:bpn; nrms[pp]:.la._norm2 bpn]];
                  [bqn:nq*((bq%nq)-cpq*bp%np);
                   if[not all 0f=bqn-bq; if[ac>maxc; maxc:ac]; rotated:1b; B[qq]:bqn; nrms[qq]:.la._norm2 bqn]]];
                [cs:$[qr0<1e-150;
                   [tt:cpq*qr0*$[nq>=np;1f;-1f]; cc:1f%sqrt 1f+tt*tt; (tt; cc; tt*cc)];
                   [iq:mx%mn; .la._jacobi_cs ($[nq>=np;iq-qr0;qr0-iq])%2f*cpq]];
                 tt:cs 0; cc:cs 1; sn:cs 2;
                 if[0f<>tt;
                   bpn:(cc*bp)-sn*bq;
                   bqn:(sn*bp)+cc*bq;
                   if[(not all 0f=bpn-bp) or not all 0f=bqn-bq;
                     if[ac>maxc; maxc:ac];
                     rotated:1b;
                     B[pp]:bpn;
                     B[qq]:bqn;
                     if[want_vecs;
                       vp:Vt pp; vq:Vt qq;
                       Vt[pp]:(cc*vp)-sn*vq;
                       Vt[qq]:(sn*vp)+cc*vq];
                     nrms[pp]:.la._norm2 bpn;
                     nrms[qq]:.la._norm2 bqn]]]]]]];
        qq+:1];
      pp+:1];
    if[(maxc<=tol) or not rotated; converged:1b];
    sweep+:1];
  if[not converged; '"svd: did not converge"];
  ord:idesc nrms;
  svals:nrms ord;
  if[not want_vecs; :`u`s`v`scale!((); svals; (); sc)];
  B:B ord; Vt:Vt ord;
  Ur:.la._svd_complete_u[B;svals];
  `u`s`v`scale!(Q mmu flip Ur; svals; flip Vt; sc)
 };

/ @desc Thin singular value decomposition A = U diag(s) V' via QR + one-sided Jacobi
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @return dict — `u (m x k), `s (descending length-k float[]), `v (n x k), k = m & n
.la.svd:{[A]
  r:.la._svd_raw[.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];1b];
  `u`s`v!(r`u; (r`scale)*r`s; r`v)
 };

/ Effective rank from descending unscaled singular values using exact zero comparison.
.la._eff_rank:{[svals;rc]
  s0:first svals;
  if[0f=s0; :0];
  if[0f=rc; :`long$sum 0f<svals];
  ct:rc*s0;
  $[(.la._DBL_MIN<=ct) and ct<0w; `long$sum 0f<svals-ct; `long$sum 0f<(svals%s0)-rc]
 };

/ Overflow/underflow-safe elementwise (u * bs) / (s * sc) for least-squares projection.
.la._lstsq_div:{[u;s;bs;sc]
  if[0f=u; :0f];
  den:s*sc;
  if[(1f=bs) and (den>=.la._DBL_MIN) and den<0w; :u%den];
  ratio:bs%sc;
  us:u%s;
  if[(ratio>=.la._DBL_MIN) and (ratio<0w) and (0w>abs us) and .la._DBL_MIN<=abs us; :us*ratio];
  (signum u)*exp ((log abs u)+log bs)-(log s)+log sc
 };

/ Solve one 1-D RHS column bcol using thin SVD factors (uk, vk, sk, sc).
.la._lstsq_col:{[uk;vk;sk;sc;bcol]
  bm:max abs bcol;
  if[0f=bm; :(count vk)#0f];
  bs:$[bm<1e-290; bm; 1f];
  utb:(flip uk) mmu $[bm<1e-290; bcol%bs; bcol];
  if[any (null utb) or 0w=abs utb;
    bs:bm;
    utb:(flip uk) mmu bcol%bs];
  y:.la._lstsq_div[;;bs;sc]'[utb;sk];
  ym:max abs y;
  if[0f=ym; :(count vk)#0f];
  $[(ym>1e300) or ym<1e-290; ym*vk mmu y%ym; vk mmu y]
 };

/ @desc Rank-aware minimum-norm least squares min ||A x - b||_2 with explicit rcond cutoff
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side (m rows)
/ @param rcond:float — relative singular-value cutoff (>= 0, or 0n for max(m,n)*eps)
/ @return dict — `x (solution), `rank (effective long rank), `sv (descending singular values)
.la.lstsq_rcond:{[A;b;rcond]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  m:count Af; n:count first Af;
  rhs:.la._check_rhs[b;m;"A"];
  is2d:rhs 0; bf:rhs 1;
  rc:.la._check_nonneg[rcond;"rcond";1b;(m|n)*.la._EPS];
  r:.la._svd_raw[Af;1b];
  sc:r`scale; s0:r`s;
  rk:$[0f=sc; 0; .la._eff_rank[s0;rc]];
  x:$[rk=0;
    $[is2d; n#enlist (count first bf)#0f; n#0f];
    [uk:(rk#) each r`u; vk:(rk#) each r`v; sk:rk#s0;
     $[is2d; flip .la._lstsq_col[uk;vk;sk;sc;] each flip bf; .la._lstsq_col[uk;vk;sk;sc;bf]]]];
  `x`rank`sv!(x; rk; sc*s0)
 };

/ @desc Rank-aware minimum-norm least squares with default cutoff max(m,n)*eps
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @param b:float[]|float[][] — 1-D vector or 2-D matrix right-hand side (m rows)
/ @return dict — `x (solution), `rank (long), `sv (descending singular values)
.la.lstsq:{[A;b]
  .la.lstsq_rcond[A;b;0n]
 };

/ Compute n x m pseudoinverse from _svd_raw result and relative cutoff rc.
.la._pinv_from_svd:{[r;m;n;rc]
  sc:r`scale;
  if[0f=sc; :n#enlist m#0f];
  rk:.la._eff_rank[r`s;rc];
  if[0=rk; :n#enlist m#0f];
  uk:(rk#) each r`u; vk:(rk#) each r`v; sk:rk#r`s;
  ut:{[sc;row;s]
    den:s*sc;
    $[(den>=.la._DBL_MIN) and den<0w; row%den; .la._lstsq_div[;s;1f;sc] each row]
   }[sc]'[flip uk;sk];
  .la.validate[not any (null r0) or 0w=abs r0:raze ut;"pseudoinverse overflowed"];
  res:vk mmu ut;
  .la.validate[not any (null r1) or 0w=abs r1:raze res;"pseudoinverse overflowed"];
  res
 };

/ @desc Moore-Penrose pseudoinverse via thin SVD (cutoff max(m,n)*eps*max sv)
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @return float[][] — n x m pseudoinverse matrix
.la.pinv:{[A]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  m:count Af; n:count first Af;
  .la._pinv_from_svd[.la._svd_raw[Af;1b];m;n;(m|n)*.la._EPS]
 };

/ @desc Numerical matrix rank via thin SVD (cutoff max(m,n)*eps*max sv)
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @return long — numerical rank
.la.rank:{[A]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  r:.la._svd_raw[Af;0b];
  $[0f=r`scale; 0; .la._eff_rank[r`s;((count Af)|count first Af)*.la._EPS]]
 };

/=============================================================================
/ STATSMODELS LINEAR ALGEBRA TOOLS (tools.linalg.*, tools.tools.*)
/=============================================================================

/ Parse and validate an options dictionary against defaults defs.
.la._parse_opts:{[opts;defs]
  .la.validate[$[99h=type opts; (98h<>type key opts) and 98h<>type value opts; 0b];"opts must be a dictionary"];
  ks:key opts;
  .la.validate[$[0=count ks; (type ks) in 0 11h; 11h=type ks];"opts keys must be symbols"];
  if[0=count ks; :defs];
  .la.validate[(count ks)=count distinct ks;"duplicate option key(s)"];
  bad:ks where not ks in key defs;
  .la.validate[0=count bad;"unknown option: ",", " sv string bad];
  (key defs)!{[d;o;k] $[k in key o; o k; d k]}[defs;opts;] each key defs
 };

/ Validate boolean scalar option.
.la._check_bool:{[v;nm]
  .la.validate[-1h=type v;nm," must be a boolean scalar"];
  v
 };

/ @desc Log-determinant of a symmetric positive-definite matrix (statsmodels tools.linalg.logdet_symm)
/ @param A:float[][] — non-empty symmetric positive-definite square finite numeric matrix
/ @param opts:dict — options: check_symm (0b), tol (1e-10)
/ @return float — 2 * sum log diag(chol(A))
.la.logdet_symm:{[A;opts]
  M:.la._check_sq_invalid[A;"A must be a non-empty square finite numeric matrix"];
  o:.la._parse_opts[opts;`check_symm`tol!(0b;1e-10)];
  cs:.la._check_bool[o`check_symm;"check_symm"];
  tol:.la._check_nonneg[o`tol;"tol";0b;0f];
  if[cs;
    .la.validate[$[0f=tol; all raze 0f=M-flip M;
      [s:max abs raze M; $[0f=s; 1b; [Ms:M%s; all raze 0f>=(abs Ms-flip Ms)-tol]]]];"A must be symmetric"];
    if[not all raze 0f=M-flip M; d0:.la.diag M; M:@'[(0.5*M)+0.5*flip M;til count M;:;d0]]];
  if[not cs;
    / Mirror lower triangle via single transpose so Cholesky factors lower triangle.
    M:{[r;c;i] ((i+1)#r),(i+1)_c}'[M;flip M;til count M]];
  .la.logdet M
 };

/ Exact-order comparison of v * sc against finite tv >= 0 without overflow, underflow, or log rounding.
.la._cmp_scaled:{[v;sc;tv]
  if[0f=v; :$[0f=tv; 0; -1]];
  if[0f=tv; :1];
  if[0f=sc-1f; :$[0f<v-tv; 1; 0f<tv-v; -1; 0]];
  p:v*sc;
  if[0w=p; :1];
  if[(p>=.la._DBL_MIN) or 0f<sc-1f; :$[0f<p-tv; 1; 0f<tv-p; -1; 0]];
  q:tv%sc;
  $[0w=q; -1; 0f<v-q; 1; 0f<q-v; -1; 0]
 };

/ @desc Matrix square root (or inverse square root) via SVD (statsmodels tools.linalg.matrix_sqrt)
/ @param A:float[][] — non-empty square finite numeric matrix (n x n)
/ @param opts:dict — options: inverse (0b), full (0b), nullspace (0b), threshold (1e-15)
/ @return float[][] — k x n (full=0b) or n x n (full=1b) matrix square root
.la.matrix_sqrt:{[A;opts]
  M:.la._check_sq_invalid[A;"A must be a non-empty square finite numeric matrix"];
  n:count M;
  o:.la._parse_opts[opts;`inverse`full`nullspace`threshold!(0b;0b;0b;1e-15)];
  inv_f:.la._check_bool[o`inverse;"inverse"];
  full_f:.la._check_bool[o`full;"full"];
  ns_f:.la._check_bool[o`nullspace;"nullspace"];
  thr:.la._check_nonneg[o`threshold;"threshold";0b;0f];
  r:.la._svd_raw[M;1b];
  sc:r`scale; svals:r`s;
  if[0f=sc;
    if[(not ns_f) or 0f=thr; :$[full_f; n#enlist n#0f; ()]];
    .la.validate[not inv_f;"cannot invert zero singular value in nullspace"];
    :n#enlist n#0f];
  cmp:.la._cmp_scaled[;sc;thr] each svals;
  mask:$[ns_f; where 0>cmp; where 0<cmp];
  if[0=count mask; :$[full_f; n#enlist n#0f; ()]];
  if[ns_f and inv_f;
    .la.validate[all 0f<svals mask;"cannot invert zero singular value in nullspace"]];
  sq:$[inv_f; (1f%sqrt sc)%sqrt svals mask; (sqrt sc)*sqrt svals mask];
  vt:((flip r`v) mask)*sq;
  $[full_f; (r`u)[;mask] mmu vt; vt]
 };

/ Durbin-Levinson core for validated n>1 Toeplitz solve T(rf) x = bf (1-D or 2-D).
.la._stationary_solve_core:{[rf;bf;is2d]
  n:count bf;
  db:enlist rf 0;
  x:enlist bf 0;
  j:1;
  while[j<n;
    rrev:reverse j#rf;
    drev:reverse db;
    denom:1f-rrev mmu drev;
    .la.validate[(not null denom) and (0w>abs denom) and 0f<(abs denom)-n*.la._EPS;"Toeplitz matrix is singular"];
    a:(bf[j]-rrev mmu x)%denom;
    x:$[is2d; (x-drev*\:a),enlist a; (x-a*drev),a];
    if[j<n-1;
      a2:(rf[j]-rrev mmu db)%denom;
      db:(db-a2*drev),a2];
    j+:1];
  x
 };

/ Rescue 1-D Durbin-Levinson column on overflow: try power-of-2 downscale before full c.
.la._stationary_solve_rescue:{[rf;col;c]
  if[c>1e100;
    s1:2f xexp 100;
    x:s1*.la._stationary_solve_core[rf;col%s1;0b];
    if[not any (null x) or 0w=abs x; :x]];
  c*.la._stationary_solve_core[rf;col%c;0b]
 };

/ @desc Solve unit-diagonal symmetric Toeplitz linear system T(r) x = b via Durbin-Levinson
/ @param r:float[] — 1-D finite numeric autocorrelation vector (length >= count[b] - 1)
/ @param b:float[]|float[][] — non-empty 1-D vector or 2-D matrix right-hand side
/ @return float[]|float[][] — solution x matching shape of b
.la.stationary_solve:{[r;b]
  rf:.la._check_vec_finite[r;"r must be a 1-D finite numeric vector"];
  is2d:0b;
  bf:$[.la._is_num_vec b;
    [.la.validate[0<count b;"b must be non-empty"];
     .la._cast_vec_finite b];
    [is2d:1b;
     .la._check_rect_finite[b;"b must be a non-empty 1-D vector or 2-D matrix"]]];
  n:count bf;
  .la.validate[(count rf)>=n-1;"r must have length at least (count b) - 1"];
  if[n=1; :bf];
  if[not is2d;
    bs:max abs bf;
    x:$[(bs>0f) and bs<1e-290; bs*.la._stationary_solve_core[rf;bf%bs;0b]; .la._stationary_solve_core[rf;bf;0b]];
    if[(bs>=1e-290) and any (null x) or 0w=abs x;
      x:.la._stationary_solve_rescue[rf;bf;bs]];
    .la.validate[not any (null x) or 0w=abs x;"solution overflowed"];
    :x];
  cs:max abs bf;
  sc:?[(cs>0f) and cs<1e-290; cs; 1f];
  scaled:any 0f<>sc-1f;
  x:.la._stationary_solve_core[rf;$[scaled; bf%\:sc; bf];1b];
  if[scaled; x:x*\:sc];
  bad:where (0f=sc-1f) and (cs>0f) and any (null x) or 0w=abs x;
  if[0<count bad;
    bt:flip bf; xt:flip x;
    xt[bad]:.la._stationary_solve_rescue[rf;;]'[bt bad;cs bad];
    x:flip xt];
  xr:raze x;
  .la.validate[not any (null xr) or 0w=abs xr;"solution overflowed"];
  x
 };

/ @desc Orthonormal matrix T satisfying C T = 0 and T' T = I via full QR (full null-space basis when rank(C) = m)
/ @param C:float[][] — non-empty 2-D finite numeric constraint matrix (m x p)
/ @return float[][] — p x max(0, p-m) orthonormal matrix (p empty float rows when m >= p)
.la.transf_constraints:{[C]
  Cf:.la._check_rect_finite[C;"C must be a non-empty 2-D finite numeric matrix"];
  m:count Cf;
  Q:(.la.qr_full flip Cf)`q;
  (m _) each Q
 };

/ @desc Extended Moore-Penrose pseudoinverse returning pinv and singular values (statsmodels pinv_extended)
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @param rcond:float — relative singular-value cutoff (>= 0, or 0n for 1e-15)
/ @return dict — `pinv (n x m) and `sv (descending singular values)
.la.pinv_ext:{[A;rcond]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  rc:.la._check_nonneg[rcond;"rcond";1b;1e-15];
  r:.la._svd_raw[Af;1b];
  `pinv`sv!(.la._pinv_from_svd[r;count Af;count first Af;rc]; (r`scale)*r`s)
 };

/ Column-pivoted Householder QR R-diagonal without column normalization (unlike _qr_piv,
/ whose unit-norm columns alter R-diagonal magnitudes and rank cutoffs).
.la._qr_piv_rdiag:{[Af]
  m:count Af; n:count first Af; kmax:m&n;
  ra:abs raze Af;
  pos:ra where ra>0f;
  if[0=count pos; :`rdiag`scale!(`float$(); 0f)];
  mxp:max pos; mnp:min pos;
  sc:.la._scale_factor[m;mxp;mnp];
  C:flip $[1f=sc; Af; Af%sc];
  rdiag:`float$();
  k:0;
  done:0b;
  while[(k<kmax) and not done;
    cnorms:.la._norm2 each C;
    best:first idesc cnorms;
    bnorm:cnorms best;
    if[0f=bnorm; done:1b];
    if[not done;
      h:.la._hh_vec C best;
      v:h 0; tau:h 1; d:h 2;
      rdiag,:abs d;
      if[k<kmax-1;
        rem:$[best=0; 1_C; (best#C),(best+1)_C];
        if[tau>0f; rem-:(tau*rem mmu v)*\:v];
        C:1_'rem];
      k+:1]];
  `rdiag`scale!(rdiag; sc)
 };

/ Count non-negative values satisfying vals * sc > tv without intermediate overflow/underflow.
.la._count_gt_scaled:{[vals;sc;tv]
  if[0f=sc-1f; :`long$sum 0f<vals-tv];
  if[0f=tv; :`long$sum 0f<vals];
  `long$sum 0<.la._cmp_scaled[;sc;tv] each vals
 };

/ @desc Numerical matrix rank via pivoted QR, SVD, or normalized Gram eigenvalues
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @param opts:dict — options: tol (0n for automatic), method (`qr, `svd, or `ip)
/ @return long — numerical rank
.la.matrix_rank:{[A;opts]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  o:.la._parse_opts[opts;`tol`method!(0n;`qr)];
  meth:o`method;
  .la.validate[$[-11h=type meth; meth in `qr`svd`ip; 0b];"method must be `qr, `svd, or `ip"];
  tv:.la._check_nonneg[o`tol;"tol";1b;0n];
  if[meth=`svd;
    if[null tv; :.la.rank Af];
    r:.la._svd_raw[Af;0b];
    if[0f=r`scale; :0];
    :.la._count_gt_scaled[r`s;r`scale;tv]];
  if[meth=`qr;
    qr:.la._qr_piv_rdiag Af;
    rdiag:qr`rdiag;
    if[0=count rdiag; :0];
    if[null tv; :`long$sum 0f<rdiag-(first rdiag)*(count first Af)*.la._EPS];
    :.la._count_gt_scaled[rdiag;qr`scale;tv]];
  At:flip Af;
  cm:max each abs At;
  nz:where cm>0f;
  if[0=count nz; :0];
  As:At[nz]%cm nz;
  cn:.la._norm2 each As;
  Cn:As%cn;
  G:Cn mmu flip Cn;
  evals:0f|first .la._jacobi_sym[G;0b;"invalid_arg";"eigh"];
  em:max evals;
  cthr:$[null tv; (em*count nz)*.la._EPS; tv];
  `long$sum 0f<evals-cthr
 };

/ @desc Orthonormal m x r basis from top r left singular vectors (spans col(A) when r = rank(A))
/ @param A:float[][] — non-empty 2-D finite numeric matrix (m x n)
/ @param opts:dict — options: r (0N for automatic numerical rank, or integer in [0, min(m, n)])
/ @return float[][] — m x r orthonormal basis (m empty float rows when effective r = 0)
.la.fullrank:{[A;opts]
  Af:.la._check_rect_finite[A;"A must be a non-empty 2-D finite numeric matrix"];
  m:count Af; n:count first Af; k:m&n;
  o:.la._parse_opts[opts;enlist[`r]!enlist 0N];
  rv:o`r;
  use_auto:rv~0N;
  if[not use_auto;
    .la.validate[(type rv) in -5 -6 -7h;"r must be a finite integer scalar or 0N"];
    .la.validate[(not null rv) and not .la._has_int_inf rv;"r must be a finite integer scalar or 0N"];
    rk:`long$rv;
    .la.validate[rk within (0;k);"r must be between 0 and min(m, n)"];
    if[rk=0; :m#enlist `float$()]];
  sd:.la._svd_raw[Af;1b];
  if[use_auto;
    rk:$[0f=sd`scale; 0; .la._eff_rank[sd`s;(m|n)*.la._EPS]]];
  if[rk=0; :m#enlist `float$()];
  (rk#) each sd`u
 };

/ @desc Test whether linear contrast C is estimable on design matrix D (statsmodels tools.tools.isestimable)
/ @param C:float[]|float[][] — 1-D vector (length p) or 2-D matrix (q x p) contrast
/ @param D:float[][] — non-empty 2-D finite numeric design matrix (n x p)
/ @return boolean — 1b if rowspace(C) is contained in rowspace(D), else 0b
.la.isestimable:{[C;D]
  Df:.la._check_rect_finite[D;"D must be a non-empty 2-D finite numeric matrix"];
  p:count first Df;
  Cf:$[.la._is_num_vec C;
    [.la.validate[p=count C;"C must have the same number of columns as D"];
     enlist .la._cast_vec_finite C];
    [cm:.la._check_rect_finite[C;"C must be a 1-D vector or 2-D matrix matching columns of D"];
     .la.validate[p=count first cm;"C must have the same number of columns as D"];
     cm]];
  r:.la._svd_raw[Df;1b];
  if[0f=r`scale; :0f=max abs raze Cf];
  tol:((count Df)|p)*.la._EPS;
  rk:.la._eff_rank[r`s;tol];
  if[rk=p; :1b];
  sr:rk#r`s;
  s0:first sr;
  Vrt:flip (rk#) each r`v;
  all {[Vrt;sr;s0;tol;c]
    cm:max abs c;
    if[0f=cm; :1b];
    u:c%cm;
    u%:.la._norm2 u;
    ptol:tol*1f|.la._norm2 (Vrt mmu u)*s0%sr;
    0f>=(.la._norm2 .la._cgs_orth[Vrt;u;2])-ptol
   }[Vrt;sr;s0;tol;] each Cf
 };
