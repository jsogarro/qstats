/=============================================================================
/ diagnostics.q -- OLS regression diagnostics
/ Namespaces: .lm (minimal OLS fit), .diag (diagnostics)
/ Wave 6 of qstats master plan.
/ References: statsmodels (matches statsmodels.OLS().fit() and the
/ OLSInfluence diagnostics).
/=============================================================================

.diag.validate:{[check;msg]
  if[not check;'`$"invalid_arg: ",msg];
 };

.diag._is_num_vec:{[v]
  t:type v;
  $[t in 5 6 7 8 9h; 0<count v; 0h=t; $[0<count v; all (type each v) in -5 -6 -7 -8 -9h; 0b]; 0b]
 };

.diag._has_int_inf:{[v]
  t:type v;
  $[5h=t; any 0Wh=abs v;
    6h=t; any 0Wi=abs v;
    7h=t; any 0W=abs v;
    0h=t; any {[x]
      tx:type x;
      $[-5h=tx; 0Wh=abs x;
        -6h=tx; 0Wi=abs x;
        -7h=tx; 0W=abs x;
        tx in 0 5 6 7h; .diag._has_int_inf x;
        0b]} each v;
    0b]
 };

/=============================================================================
/ Minimal OLS infrastructure (.lm namespace)
/=============================================================================

/ Solve upper-triangular r x r system R x = b by back-substitution.
.lm._triu_solve:{[R;b]
  r:count b;
  x:r#0f;
  i:r-1;
  while[i>=0;
    s:$[i<r-1; sum R[i;j]*x j:(i+1)_til r; 0f];
    x[i]:(b[i]-s)%R[i;i];
    i-:1];
  x
 };

/ Column-normalized Householder QR with column pivoting.
/ For n x m matrix A, satisfies A[;perm] = (Q mmu R) mmu .la.diag_matrix (cmax*sn) perm.
/ Returns Q (n x r orthonormal), R (r x r upper-triangular),
/ perm (first r original column indices), norms/cmax/sn (column scale factors), and rank r.
.lm._qr_piv:{[A]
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
  apply_h:{[k;v;tau;c] t:k _ c; (k#c),t-(tau*sum v*t)*v};
  C:{[a;as;s;nm] $[0w=nm; as%s; a%nm]}'[At nz;As;sn_nz;norms nz];
  perm:nz;
  pnz:count nz;
  kmax:n&pnz;
  vecs:();
  taus:`float$();
  k:0;
  done:0b;
  while[(k<kmax) and not done;
    rem_cols:k _' k _ C;
    cnorms:.la._norm2 each rem_cols;
    best:first idesc cnorms;
    if[0f=cnorms best; done:1b];
    if[not done;
      if[best>0;
        j:k+best;
        tmp:C k; C[k]:C j; C[j]:tmp;
        tp:perm k; perm[k]:perm j; perm[j]:tp];
      x:k _ C k;
      nx:.la._norm2 x;
      s:$[x[0]>=0f; nx; neg nx];
      v:x;
      v[0]:x[0]+s;
      tau:2f%sum v*v;
      vecs,:enlist v;
      taus,:tau;
      C[k]:(k#C k),(neg s),((n-1)-k)#0f;
      if[k<pnz-1;
        C:((k+1)#C),apply_h[k;v;tau;] each (k+1)_C];
      k+:1]];
  steps:count taus;
  if[0=steps; :zero_qr];
  rdiag:abs {[C;i] C[i;i]}[C;] each til steps;
  tol:((n|m)*1e-14)*first rdiag;
  r:sum rdiag>tol;
  if[0=r; :zero_qr];
  Qcols:{[n;i] z:n#0f; z[i]:1f; z}[n;] each til r;
  kk:r-1;
  while[kk>=0;
    Qcols:apply_h[kk;vecs kk;taus kk;] each Qcols;
    kk-:1];
  Q:flip Qcols;
  R:flip (r#) each r#C;
  `Q`R`perm`norms`cmax`sn`rank!(Q;R;r#perm;norms;cmax;sn;r)
 };

/ Fit OLS regression y ~ X via column-pivoted Householder QR.
/ X must include the intercept column (if needed).
/ Returns a model dictionary with:
/   X, y, beta, residuals, fitted, leverage, n, p, rss, tss, XtX_inv
.lm.fit:{[X;y]
  .diag.validate[(0h=type X) and 0<count X;"X must be a non-empty 2-D numeric matrix"];
  .diag.validate[.diag._is_num_vec y;"y must be a non-empty 1-D numeric vector"];
  n:count y;
  p:count first X;
  .diag.validate[n=count X;"X and y must have the same number of rows"];
  .diag.validate[(p>=1) and (all .diag._is_num_vec each X) and all p=count each X;"X must be a rectangular 2-D numeric matrix"];
  .diag.validate[n>p;"more observations than parameters required"];
  .diag.validate[(not .diag._has_int_inf X) and not .diag._has_int_inf y;"X and y must be finite"];
  Xf:"f"$X;
  yf:"f"$y;
  rx:raze Xf;
  .diag.validate[(not any (null rx) or 0w=abs rx) and not any (null yf) or 0w=abs yf;"X and y must be finite"];
  qr:.lm._qr_piv Xf;
  .diag.validate[p=qr`rank;"design matrix X is rank-deficient"];
  Q:qr`Q;
  R:qr`R;
  perm:qr`perm;
  cmax:qr`cmax;
  sn:qr`sn;
  bp:.lm._triu_solve[R;(flip Q) mmu yf];
  beta:p#0f;
  beta[perm]:(bp%sn perm)%cmax perm;
  fitted:Xf mmu beta;
  resid:yf-fitted;
  / Hat matrix diagonal: H = Q Q^T, so h_i = ||Q_i||^2 without forming (X'X)^-1.
  H_diag:sum each Q*Q;
  / (X'X)^-1 = U U^T where U[perm[i]] = (Rinv[i] / sn[perm[i]]) / cmax[perm[i]].
  Rinv:flip .lm._triu_solve[R;] each .la.eye p;
  U:p#enlist p#0f;
  U[perm]:(Rinv%sn perm)%cmax perm;
  XtX_inv:U mmu flip U;
  rss:sum resid*resid;
  tss:$[0f=(max yf)-min yf; 0f; sum (yf-avg yf) xexp 2];
  `X`y`beta`residuals`fitted`leverage`n`p`rss`tss`XtX_inv!(Xf;yf;beta;resid;fitted;H_diag;n;p;rss;tss;XtX_inv)
 };

/=============================================================================
/ 1. Multicollinearity Diagnostics
/=============================================================================

/ Variance Inflation Factor for each predictor (excluding intercept).
/ Assumes the first column of X is the intercept (all 1s).
/ VIF_j = 1 / (1 - R_j^2) where R_j^2 comes from regressing X[;j] on the
/ other predictors (and the intercept).
.diag.vif:{[model]
  X:model`X;
  p:model`p;
  / For each predictor j in 1..p-1 (skip intercept at index 0):
  vif_one:{[X;j]
    n:count X;
    pcols:count first X;
    Xj:X[;j];
    other_cols:where (til pcols)<>j;
    Xo:X[;other_cols];
    / Regress Xj ~ Xo
    XoTXo_inv:"f"$inv .la.crossprod Xo;
    b:XoTXo_inv mmu (flip Xo) mmu Xj;
    fit:Xo mmu b;
    rss_j:sum (Xj-fit) xexp 2;
    tss_j:sum (Xj-avg Xj) xexp 2;
    rsq:1f-rss_j%tss_j;
    1f%1f-rsq
   };
  vif_one[X;] each 1+til p-1
 };

/=============================================================================
/ 2. Influential Observations
/=============================================================================

/ Cook's distance per observation. Uses internal (in-sample) MSE:
/   D_i = (r_i^2 / p) * h_i / (1 - h_i)
/ where r_i is the internally studentized residual:
/   r_i = e_i / sqrt(MSE * (1 - h_i))
.diag.cooks_distance:{[model]
  resid:model`residuals;
  h:model`leverage;
  p:model`p;
  n:model`n;
  mse:(model`rss)%n-p;
  std_resid:resid%sqrt mse*1f-h;
  ((std_resid*std_resid)%p)*h%1f-h
 };

/ Leverage (diagonal of the hat matrix). The model already carries it; this
/ accessor exists so callers don't have to know the dict key.
.diag.leverage:{[model] model`leverage};

/ DFFITS per observation: r_studentized_external * sqrt(h_i / (1 - h_i)).
/ Uses externally studentized residuals (MSE without observation i):
/   sigma_(i)^2 = ((n-p)*MSE - e_i^2/(1-h_i)) / (n-p-1)
.diag.dffits:{[model]
  resid:model`residuals;
  h:model`leverage;
  p:model`p;
  n:model`n;
  rss:model`rss;
  mse:rss%n-p;
  / External studentized variance per observation
  ei2_over_1mh:(resid*resid)%1f-h;
  sigma_ext_sq:((n-p)*mse)-ei2_over_1mh;
  sigma_ext_sq%:(n-p)-1f;
  r_ext:resid%sqrt sigma_ext_sq*1f-h;
  r_ext*sqrt h%1f-h
 };

/ DFBETAS: n x p matrix. For observation i and coefficient j:
/   DFBETAS_{i,j} = ((X^T X)^-1 x_i)_j * e_i / ((1 - h_i) * sigma_(i) * sqrt((X^T X)^-1_{jj}))
/ Row-normalizes R^-1 (canceling column norms analytically) and scales residuals
/ by max|e| so extreme predictor or response scales cannot overflow/underflow.
.diag.dfbetas:{[model]
  X:model`X;
  resid:model`residuals;
  h:model`leverage;
  p:model`p;
  n:model`n;
  me:max abs resid;
  es:$[me>0f; resid%me; resid];
  rss_s:sum es*es;
  ei2_over_1mh:(es*es)%1f-h;
  sigma_ext:sqrt (0f|rss_s-ei2_over_1mh)%(n-p)-1f;
  qr:.lm._qr_piv X;
  Q:qr`Q;
  Rinv:flip .lm._triu_solve[qr`R;] each .la.eye p;
  W:p#enlist p#0f;
  W[qr`perm]:Rinv%.la._norm2 each Rinv;
  (Q mmu flip W)*es%(1f-h)*sigma_ext
 };

/=============================================================================
/ 3. Autocorrelation
/=============================================================================

/ Durbin-Watson test for first-order autocorrelation in residuals.
/ DW in [0, 4]; DW=2 means no autocorrelation.
/ greater: p = P(DW <= observed); less: 1 - p; two.sided: 2 min(p, 1 - p),
/ as lmtest::dwtest(alternative=).
/ Beta approximation on DW/4 matched to the exact null mean and variance;
/ measured error vs the exact p-value is ~1e-3 at n=30 and ~3e-7 at n=1000.
/ With M = I - X (X'X)^-1 X', A = D'D (D = row differencing), k = n - p,
/ t1 = tr(MA), t2 = tr(MAMA):
/   mean = t1/k,  var = 2(k t2 - t1^2) / (k^2 (k+2)).
/ The traces use X'AX and X'A^2X, so cost is O(n p^2) with no n x n matrices.
.diag.durbin_watson_alt:{[model;alt]
  X:model`X;
  ee:model`residuals;
  nn:model`n;
  pp:model`p;
  kk:nn-pp;
  .diag.validate[kk>1;"durbin_watson needs n > p + 1"];
  .htest.validate_alt alt;
  numer:sum ((1_ee)-(-1_ee)) xexp 2;
  denom:sum ee*ee;
  dw:numer%denom;
  XtX_inv:"f"$model`XtX_inv;
  dX:(1_X)-(-1_X);
  zrow:enlist pp#0f;
  AX:(zrow,dX)-dX,zrow;
  BB:(flip dX) mmu dX;
  SB:XtX_inv mmu BB;
  t1:((2f*nn)-2f)-sum raze XtX_inv*BB;
  t2:(((6f*nn)-8f)-2f*sum raze XtX_inv*(flip AX) mmu AX)+sum raze SB*flip SB;
  mu_dw:t1%kk;
  var_dw:2f*((kk*t2)-t1*t1)%(kk*kk)*kk+2;
  a_param:(mu_dw*((mu_dw*(4f-mu_dw)%var_dw)-1f))%4f;
  b_param:(4f-mu_dw)*a_param%mu_dw;
  pval:.dist.pbeta[dw%4f;a_param;b_param];
  pval:$[alt=`greater;pval;alt=`less;1f-pval;2f*pval&1f-pval];
  `statistic`df`p_value`method`alternative`ci!(dw;0n;pval;"Durbin-Watson test for autocorrelation";string alt;(0n;0n))
 };
.diag.durbin_watson:{[model] .diag.durbin_watson_alt[model;`greater]};

/=============================================================================
/ 4. Heteroskedasticity Tests
/=============================================================================

/ Orthogonal projection of vector v onto column space of orthonormal Q.
.lm._qr_proj:{[Q;v] Q mmu (flip Q) mmu v};

/ Boolean mask of explicit non-zero constant columns in column-list colsX.
.diag._const_cols:{[colsX] {(0f=(max x)-min x) and 0f<>first x} each colsX};

/ Scale residuals by max|e| before squaring so e^2 cannot overflow/underflow.
.diag._scaled_sq:{[e] me:max abs e; $[me>0f; {x*x} e%me; (count e)#0f]};

/ Centered R^2 of auxiliary regression u ~ Q, clamped to [0, 1] (0 when u is constant).
.diag._aux_rsq:{[Q;u]
  if[0f=(max u)-min u; :0f];
  uc:u-avg u;
  d:uc-.lm._qr_proj[Q;uc];
  tss:sum uc*uc;
  $[tss<=0f; 0f; 0f|1f&1f-(sum d*d)%tss]
 };

/ Breusch-Pagan LM test, Koenker's studentized form.
/ Regress e^2 on X; LM = n * R^2 ~ chi^2(p-1).
/ Matches statsmodels.stats.diagnostic.het_breuschpagan defaults when X
/ includes an explicit constant, and also supports implicit constants.
.diag.breusch_pagan:{[model]
  X:model`X;
  e:model`residuals;
  n:model`n;
  p:model`p;
  .diag.validate[p>=2;"breusch_pagan requires at least two columns including a constant"];
  .diag.validate[.diag._has_const X;"breusch_pagan requires a constant in X"];
  u:.diag._scaled_sq e;
  Q:(.lm._qr_piv X)`Q;
  rsq:.diag._aux_rsq[Q;u];
  lm:n*rsq;
  df:p-1;
  pval:last .special._gammainc_pq[df%2f;lm%2f];
  `statistic`df`p_value`method`alternative`ci!(lm;df;pval;"Breusch-Pagan (Koenker) test";"two.sided";(0n;0n))
 };

/ White's test: auxiliary regression includes original X plus squares and
/ pairwise cross-products of non-constant columns (scaled to prevent overflow).
/ Uses column-pivoted Householder QR so collinear auxiliary terms (e.g. 0/1
/ dummies where d^2 = d), implicit constants, and wide designs match
/ statsmodels het_white with df = rank(X_aug) - 1.
.diag.white_test:{[model]
  X:model`X;
  e:model`residuals;
  n:model`n;
  p:model`p;
  .diag.validate[p>=2;"white_test requires at least two columns including a constant"];
  colsX:flip "f"$X;
  is_const:.diag._const_cols colsX;
  .diag.validate[.diag._has_const X;"white_test requires a constant in X"];
  nonconst:where not is_const;
  .diag.validate[0<count nonconst;"white_test requires at least one non-constant predictor"];
  nc_scaled:{s:max abs x; $[s>0f; x%s; x]} each colsX nonconst;
  sq_cols:{x*x} each nc_scaled;
  pairs:();
  cn:count nc_scaled;
  if[cn>1;
    i:0;
    while[i<cn-1;
      j:i+1;
      while[j<cn;
        pairs,:enlist (nc_scaled i)*nc_scaled j;
        j+:1];
      i+:1]];
  X_aug:flip colsX,sq_cols,pairs;
  qr:.lm._qr_piv X_aug;
  df:(qr`rank)-1;
  .diag.validate[df>0;"white_test auxiliary design has zero model degrees of freedom"];
  u2:.diag._scaled_sq e;
  rsq:.diag._aux_rsq[qr`Q;u2];
  lm:n*rsq;
  pval:last .special._gammainc_pq[df%2f;lm%2f];
  `statistic`df`p_value`method`alternative`ci!(lm;df;pval;"White's test for heteroskedasticity";"two.sided";(0n;0n))
 };

/=============================================================================
/ 5. Normality of Residuals
/=============================================================================

/ Jarque-Bera on residuals -- thin wrapper over Wave 5's .htest.jarque_bera.
.diag.jarque_bera:{[model] .htest.jarque_bera model`residuals};

/=============================================================================
/ 6. Model Selection Criteria
/=============================================================================

/ True iff X has an explicit non-zero constant column or spans the vector of 1s.
.diag._has_const:{[X]
  colsX:flip "f"$X;
  if[any .diag._const_cols colsX; :1b];
  n:count X;
  qr:.lm._qr_piv X;
  if[0=qr`rank; :0b];
  ones:n#1f;
  res:ones-.lm._qr_proj[qr`Q;ones];
  (.la._norm2 res)<=1e-10*sqrt n
 };

/ R^2 and adjusted R^2. Uses centered TSS and (n - 1) when X contains a
/ constant (explicit or implicit); uncentered TSS and n otherwise (matching
/ statsmodels OLSResults.rsquared / rsquared_adj).
.diag.rsquared:{[model]
  rss:model`rss;
  n:model`n;
  p:model`p;
  kc:$[.diag._has_const model`X; 1f; 0f];
  yf:model`y;
  if[$[kc>0f; 0f=(max yf)-min yf; all 0f=yf]; :`rsq`adj_rsq!(0n;0n)];
  tss:$[kc>0f; model`tss; sum yf*yf];
  rt:$[(tss>=1e-300) and (tss<0w) and (rss>=1e-300) and rss<0w; rss%tss;
    `residuals in key model;
    [mu:$[0w=abs sum yf; sum yf%count yf; avg yf];
     yt:$[kc>0f; yf-mu; yf];
     s:max abs yt;
     if[s<=0f; :`rsq`adj_rsq!(0n;0n)];
     q:(.la._norm2 (model`residuals)%s)%.la._norm2 yt%s;
     q*q];
    tss<=0f; :`rsq`adj_rsq!(0n;0n);
    rss%tss];
  `rsq`adj_rsq!(1f-rt; 1f-(rt*(n-kc))%n-p)
 };

/ Log-likelihood for OLS under normal errors. Used by AIC/BIC.
/   ll = -n/2 * (log(2*pi) + 1 + log(RSS / n))
.diag._loglike:{[model]
  n:model`n;
  rss:model`rss;
  / log(2*pi) ~= 1.8378770664093453
  c2pi:log 2f*acos -1f;
  (neg n%2f)*(c2pi+1f)+log rss%n
 };

/ AIC matching statsmodels: AIC = -2 * ll + 2 * p, where p is the parameter
/ count (regressors including intercept).
.diag.aic:{[model]
  ll:.diag._loglike model;
  (neg 2f*ll)+2f*model`p
 };

/ BIC matching statsmodels: BIC = -2 * ll + p * log(n).
.diag.bic:{[model]
  ll:.diag._loglike model;
  (neg 2f*ll)+(model`p)*log model`n
 };

/=============================================================================
/ 7. Residual Plot Data
/=============================================================================

/ Convenience table with fitted, residuals, internally studentized residuals,
/ leverage, and Cook's distance.
.diag.residual_data:{[model]
  fitted:model`fitted;
  resid:model`residuals;
  h:model`leverage;
  n:model`n;
  p:model`p;
  mse:(model`rss)%n-p;
  std_resid:resid%sqrt mse*1f-h;
  cooks:.diag.cooks_distance model;
  ([] fitted:fitted; residuals:resid; std_residuals:std_resid; leverage:h; cooks_d:cooks)
 };
