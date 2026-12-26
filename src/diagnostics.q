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
      x:k _ C k;
      nx:.la._norm2 x;
      s:$[x[0]>=0f; nx; neg nx];
      v:x;
      v[0]:x[0]+s;
      v2:sum v*v;
      if[0f=v2; done:1b];
      if[not done;
        tau:2f%v2;
        vecs,:enlist v;
        taus,:tau;
        C[k]:(k#C k),(neg s),((n-1)-k)#0f;
        if[k<pnz-1;
          C:((k+1)#C),apply_h[k;v;tau;] each (k+1)_C];
        k+:1]]];
  steps:count taus;
  if[0=steps; :zero_qr];
  rdiag:abs {[C;i] C[i;i]}[C;] each til steps;
  r:`long$sum rdiag>tol;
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
  colsX:flip Xf;
  const_idx:where .diag._const_cols colsX;
  has_const:$[0<count const_idx; 1b; p=(.lm._qr_piv (n#1f),'Xf)`rank];
  spread:(max yf)-min yf;
  is_const_y:0f=spread;
  use_shift:(not is_const_y) and (0<count const_idx) and (0w>abs spread) and (max abs yf)>100f*spread;
  y0:$[use_shift; first yf; 0f];
  ys:$[use_shift; yf-y0; yf];
  $[is_const_y and 0<count const_idx;
    [ic:first const_idx;
     beta:p#0f;
     beta[ic]:(first yf)%first colsX ic;
     fitted:yf;
     resid:n#0f];
    [ym:max abs ys;
     qty:$[ym>0f; (flip Q) mmu ys%ym; p#0f];
     bp:.lm._triu_solve[R;qty];
     b0:bp%sn perm;
     cm:cmax perm;
     by0:b0*ym;
     beta:p#0f;
     beta[perm]:{[b;by;y;c] $[(abs by) within 2.225074e-308 1e308; by%c; 0w>abs y%c; b*y%c; (b%c)*y]}'[b0;by0;p#ym;cm];
     fb:Xf mmu beta;
     fitted_s:$[any (null fb) or 0w=abs fb; $[ym>0f; ym*Q mmu qty; n#0f]; fb];
     resid:ys-fitted_s;
     if[use_shift;
       ic:first const_idx;
       beta[ic]+:y0%first colsX ic;
       fitted:y0+fitted_s];
     if[not use_shift; fitted:fitted_s];
     if[(is_const_y and has_const) or (ym>0f) and (max abs resid)<=((p+1)*1e-15)*ym;
       resid:n#0f;
       fitted:yf]]];
  / Hat matrix diagonal: H = Q Q^T, so h_i = ||Q_i||^2 without forming (X'X)^-1.
  H_diag:sum each Q*Q;
  / (X'X)^-1 = U U^T where U[perm[i]] = (Rinv[i] / sn[perm[i]]) / cmax[perm[i]].
  Rinv:flip .lm._triu_solve[R;] each .la.eye p;
  U:p#enlist p#0f;
  U[perm]:(Rinv%sn perm)%cmax perm;
  XtX_inv:U mmu flip U;
  rss:sum resid*resid;
  tss:$[is_const_y; 0f; use_shift; sum (ys-avg ys) xexp 2; sum (yf-avg yf) xexp 2];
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

/ Scale residuals by max|e|; returns (scale; e_scaled) to avoid rss overflow/underflow.
.diag._scaled_resid:{[resid] s:max abs resid; (s; $[s>0f; resid%s; resid])};

/ Cook's distance per observation. Uses internal (in-sample) MSE:
/   D_i = (r_i^2 / p) * h_i / (1 - h_i)
/ where r_i is the internally studentized residual:
/   r_i = e_i / sqrt(MSE * (1 - h_i))
.diag.cooks_distance:{[model]
  resid:model`residuals;
  h:model`leverage;
  p:model`p;
  n:model`n;
  es:last .diag._scaled_resid resid;
  mse:(sum es*es)%n-p;
  std_resid:es%sqrt mse*1f-h;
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
  if[1>=n-p; :n#0n];
  es:last .diag._scaled_resid resid;
  rss_s:sum es*es;
  ei2_over_1mh:(es*es)%1f-h;
  sigma_ext_sq:(0f|rss_s-ei2_over_1mh)%(n-p)-1f;
  r_ext:es%sqrt sigma_ext_sq*1f-h;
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
  if[1>=n-p; :n#enlist p#0n];
  sr:.diag._scaled_resid resid;
  s0:sr 0;
  es:sr 1;
  rss_s:sum es*es;
  ei2_over_1mh:(es*es)%1f-h;
  diff:rss_s-ei2_over_1mh;
  sigma_ext:sqrt (0f|diff)%(n-p)-1f;
  qr:.lm._qr_piv X;
  Q:qr`Q;
  Rinv:flip .lm._triu_solve[qr`R;] each .la.eye p;
  W:p#enlist p#0f;
  W[qr`perm]:Rinv%.la._norm2 each Rinv;
  out:(Q mmu flip W)*es%(1f-h)*sigma_ext;
  if[(rss_s>0f) and `y in key model;
    bad:where ((1f-h)<=1e-12) or diff<=1e-12*rss_s;
    if[0<count bad;
      yf:model`y;
      k:0;
      while[k<count bad;
        i:bad k;
        idx:(til n) except i;
        qri:.lm._qr_piv X idx;
        if[p>qri`rank; out[i]:p#0n];
        if[p=qri`rank;
          yi:yf idx;
          sy:max abs yi;
          yis:$[sy>0f; yi%sy; yi];
          ri:yis-.lm._qr_proj[qri`Q;yis];
          sig_del:sqrt (sum ri*ri)%(n-p)-1f;
          sig_u:$[0f=sig_del; 0f; sig_del*sy%s0];
          out[i]:((W mmu Q i)*es i)%(1f-h i)*sig_u];
        k+:1]]];
  out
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

/ Validate finite numeric residuals and scale by max|e| before squaring.
.diag._scaled_sq:{[e]
  .diag.validate[(.diag._is_num_vec e) and not .diag._has_int_inf e;"residuals must be a finite numeric vector"];
  ef:"f"$e;
  .diag.validate[not any (null ef) or 0w=abs ef;"residuals must be finite"];
  me:max abs ef;
  $[me>0f; {x*x} ef%me; (count ef)#0f]
 };

/ Centered R^2 of auxiliary regression u ~ Q, clamped to [0, 1] (0 when u is constant).
/ Shifts u by first u before centering to avoid avg-rounding phantom signals.
.diag._aux_rsq:{[Q;u]
  if[0f=(max u)-min u; :0f];
  du:u-first u;
  uc:du-avg du;
  tss:sum uc*uc;
  if[tss<=0f; :0f];
  qtu:(flip Q) mmu uc;
  rsq:(sum qtu*qtu)%tss;
  $[rsq<=1e-28; 0f; 1f&rsq]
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
  / Center (overflow-safe) before scaling so polynomial span is translation-invariant
  center_scale:{[x]
    sc:$[4e307<max abs x; 0.25f; 1f];
    xs:sc*x;
    d:xs-first xs;
    d-:avg d;
    s:max abs d;
    $[s>0f; d%s; d]
   };
  nc_scaled:center_scale each colsX nonconst;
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

/ True iff X has an explicit non-zero constant column or spans the vector of 1s
/ (rank([1, X]) == rank(X), matching statsmodels ModelData._handle_constant).
.diag._has_const:{[X]
  Xf:"f"$X;
  if[any .diag._const_cols flip Xf; :1b];
  n:count Xf;
  r:(.lm._qr_piv Xf)`rank;
  $[0=r; 0b; r=(.lm._qr_piv (n#1f),'Xf)`rank]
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
    [sc:$[4e307<max abs yf; 0.25f; 1f];
     ys:sc*yf;
     es:sc*model`residuals;
     mu:$[0w=abs sum ys; sum ys%count ys; avg ys];
     yt:$[kc>0f; ys-mu; ys];
     s:max abs yt;
     if[s<=0f; :`rsq`adj_rsq!(0n;0n)];
     q:(.la._norm2 es%s)%.la._norm2 yt%s;
     q*q];
    tss<=0f; :`rsq`adj_rsq!(0n;0n);
    rss%tss];
  `rsq`adj_rsq!(1f-rt; 1f-(rt*(n-kc))%n-p)
 };

/ Log-likelihood for OLS under normal errors. Used by AIC/BIC.
/   ll = -n/2 * (log(2*pi) + 1 + log(RSS / n))
.diag._loglike:{[model]
  n:model`n;
  c2pi:log 2f*acos -1f;
  log_rss_n:$[`residuals in key model;
    [sr:.diag._scaled_resid model`residuals; s:sr 0; es:sr 1;
     $[0f=s; -0w; (2f*log s)+log (sum es*es)%n]];
    log (model`rss)%n];
  (neg n%2f)*(c2pi+1f)+log_rss_n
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
  es:last .diag._scaled_resid resid;
  mse:(sum es*es)%n-p;
  std_resid:es%sqrt mse*1f-h;
  cooks:.diag.cooks_distance model;
  ([] fitted:fitted; residuals:resid; std_residuals:std_resid; leverage:h; cooks_d:cooks)
 };
