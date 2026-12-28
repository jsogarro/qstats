/ model.q — Model results, evaluation and design matrices
/ License: MIT

.model.validate:{[chk;msg]
  if[not chk;'`$"invalid_arg: ",msg]
 };

.model._penalties:{[nobs;k]
  .model.validate[.opt._is_fin_int nobs;"nobs must be an integer"];
  .model.validate[.opt._is_fin_int k;"k must be an integer"];
  .model.validate[(nobs>0) and k>=0;"expected nobs > 0 and k >= 0"];
  n:`float$nobs; p:`float$k;
  / Integer subtraction keeps the count exact beyond 2^53.
  d:(nobs-k)-1;
  `aic`bic`hqic`aicc!(2f*p;p*log n;2f*p*log log n;$[d>0;2f*p*n%`float$d;0w])
 };

.model.ic:{[llf;nobs;k]
  .model.validate[.dist._is_finite_scalar llf;"llf must be finite"];
  pen:.model._penalties[nobs;k];
  r:pen-2f*llf;
  / 0w minus an infinite 2*llf would be 0n; the boundary does not depend on llf.
  if[0w=pen`aicc;r[`aicc]:0w];
  r
 };
.model.aic:{[llf;nobs;k] .model.ic[llf;nobs;k]`aic};
.model.bic:{[llf;nobs;k] .model.ic[llf;nobs;k]`bic};
.model.hqic:{[llf;nobs;k] .model.ic[llf;nobs;k]`hqic};
.model.aicc:{[llf;nobs;k] .model.ic[llf;nobs;k]`aicc};

.model._sigma:{[sigma2;nobs;k;islog]
  .la._check_bool[islog;"islog"];
  .model.validate[.dist._is_finite_scalar sigma2;"sigma2 must be finite"];
  .model.validate[islog or sigma2>0;"variance must be positive"];
  $[islog;sigma2;log sigma2]+.model._penalties[nobs;k]%nobs
 };
.model.aic_sigma:{[sigma2;nobs;k;islog] .model._sigma[sigma2;nobs;k;islog]`aic};
.model.bic_sigma:{[sigma2;nobs;k;islog] .model._sigma[sigma2;nobs;k;islog]`bic};
.model.hqic_sigma:{[sigma2;nobs;k;islog] .model._sigma[sigma2;nobs;k;islog]`hqic};
.model.aicc_sigma:{[sigma2;nobs;k;islog] .model._sigma[sigma2;nobs;k;islog]`aicc};

/ NumPy breaks half-integer ties toward the even index.
.model._round_even:{[v]
  i:floor v; d:v-i;
  i+(d>0.5) or (d=0.5) and 1=i mod 2
 };
.model.eval_iqr:{[x1;x2]
  a:.la._check_vec_finite[x1;"x1 must be a numeric vector"];
  b:.la._check_vec_finite[x2;"x2 must be a numeric vector"];
  .model.validate[(0<count a) and (count a)=count b;"expected equal non-empty vectors"];
  q:(asc a-b) .model._round_even[((count a)-1)*0.25 0.75];
  q[1]-q[0]
 };

.model._require:{[d;fields]
  .model.validate[99h=type d;"expected a dictionary"];
  .model.validate[(11h=type key d) and all fields in key d;"missing required fields"]
 };
.model._vector:{[v;n]
  .model.validate[(n=count v) and .opt._is_fin_vec v;"expected a finite vector of matching length"];
  `float$v
 };

/ Cluster fits can have fewer independent groups than residual degrees of freedom.
.model._inference:{[m]
  .model._require[m;enlist `params];
  student:$[`use_t in key m;.la._check_bool[m`use_t;"use_t"];0b];
  df:$[`df_resid_inference in key m;m`df_resid_inference;`df_resid in key m;m`df_resid;0n];
  if[student;.model.validate[.dist._is_pos_finite df;"t inference requires positive df"]];
  (student;df)
 };
.model._ci:{[est;se;alpha;inf]
  .model.validate[.dist._is_pos_finite alpha;"alpha must be in (0,1)"];
  .model.validate[alpha<1f;"alpha must be in (0,1)"];
  p:1f-alpha%2f;
  half:se*$[inf 0;.dist.qt[p;inf 1];.dist.qnorm[p;0f;1f]];
  flip (est-half;est+half)
 };
.model._inference_vector:{[v;n]
  if[9h<>type v;:.model._vector[v;n]];
  .model._vector[0f^v;n];
  v
 };
.model.conf_int:{[m;alpha]
  inf:.model._inference m;
  .model._require[m;enlist `bse];
  n:count m`params;
  beta:.model._vector[m`params;n];
  se:.model._inference_vector[m`bse;n];
  .model.validate[all (null se) or se>=0f;"negative standard error"];
  .model._ci[beta;se;alpha;inf]
 };
.model.summary:{[m]
  ci:.model.conf_int[m;0.05];
  .model._require[m;`names`tvalues`pvalues];
  n:count ci;
  .model.validate[(11h=type m`names) and n=count m`names;"expected a name per parameter"];
  ts:.model._inference_vector[m`tvalues;n]; ps:.model._inference_vector[m`pvalues;n];
  ([] name:m`names;coef:`float$m`params;std_err:`float$m`bse;stat:ts;p_value:ps;ci_lo:ci[;0];ci_hi:ci[;1])
 };

.model._contrast:{[m;R;r]
  .model._require[m;`params`cov_params];
  n:count m`params;
  beta:.model._vector[m`params;n];
  covar:.la._check_sq_invalid[m`cov_params;"expected square covariance"];
  A:.la._check_rect_finite[$[.la._is_num_vec R;enlist R;R];"invalid contrast matrix"];
  .model.validate[(n=count covar) and n=count first A;"contrast or covariance width differs from params"];
  rhs:$[0f~r;0f;.model._vector[r;count A]];
  effect:A mmu beta;
  (effect;effect-rhs;(A mmu covar) mmu flip A)
 };
.model.t_test:{[m;R;r]
  inf:.model._inference m;
  (effect;diff;V):.model._contrast[m;R;r];
  se:sqrt .la.diag V;
  .model.validate[all se>0f;"contrast variance must be positive"];
  stat:diff%se;
  z:neg abs stat;
  pv:2f*$[inf 0;.dist.pt[z;inf 1];.dist.pnorm[z;0f;1f]];
  ci:.model._ci[effect;se;0.05;inf];
  `effect`sd`tvalue`pvalue`ci`df`use_t!(effect;se;stat;pv;ci;inf 1;inf 0)
 };
.model.wald_test:{[m;R;r]
  (student;df):.model._inference m;
  (effect;diff;V):.model._contrast[m;R;r];
  / The solve cutoff only stabilizes the statistic; the df is the matrix rank, as in NumPy.
  fit:.la.lstsq_rcond[V;diff;1e-15];
  k:.la.rank V;
  .model.validate[k>0;"zero rank contrast covariance"];
  stat:sum diff*fit`x;
  $[student;
    [stat%:k;pv:.special.betainc_xy[df%df+k*stat;(k*stat)%df+k*stat;df%2f;k%2f]];
    pv:last .special._gammainc_pq[k%2f;stat%2f]];
  method:$[student;"Wald F-test";"Wald chi-square test"];
  `statistic`df`p_value`method`alternative`ci`df_denom`use_f!(stat;k;pv;method;"two.sided";0n 0n;$[student;df;0n];student)
 };

.model._missing:{[v]
  $[0h=type v;
    [.model.validate[all 10h=type each v;"expected a string column"];0=count each v];
    [.model.validate[(type v) in 1 5 6 7 8 9 10 11h;"unsupported design column"];null v]]
 };

/ Casting 0W to float would turn an integer infinity into a finite 9.2e18.
.model._has_inf:{[v] $[(type v) in 8 9h;any 0w=abs v;.la._has_int_inf v]};
.model._encode:{[col;v;na;drop]
  lv:asc distinct v where not na;
  keep:(`long$drop) _ til count lv;
  labels:$[0h=type lv;lv;string lv];
  names:`$((string col),"_"),/:labels keep;
  codes:lv?v;
  data:{[codes;na;j] ?[na;0n;`float$codes=j]}[codes;na;] each keep;
  (lv;names;data)
 };
/ xcols is a q operator, so the positional xcols argument is called xs here.
.model.design:{[t;ycol;xs] .model.design_opts[t;ycol;xs;()!()]};
.model.design_opts:{[t;ycol;xs;opts]
  flags:.la._parse_opts[opts;`add_const`drop_first`drop_na!111b];
  .model.validate[1h=type value flags;"design options must be boolean"];
  .model.validate[98h=type t;"expected a table"];
  .model.validate[-11h=type ycol;"ycol must be a symbol"];
  xs:(),xs;
  .model.validate[(11h=type xs) or 0=count xs;"xcols must be symbols"];
  .model.validate[all (ycol,xs) in cols t;"unknown column"];
  .model.validate[(type t ycol) in 1 5 6 7 8 9h;"response must be numeric"];
  terms:$[flags`add_const;`Intercept,xs;xs];
  .model.validate[(count terms)=count distinct terms;"duplicate term"];
  .model.validate[not any .model._has_inf each t ycol,xs;"non-finite value in design column"];
  missing:.model._missing each t ycol,xs;
  rows:$[flags`drop_na;where not any missing;til count t];
  .model.validate[0<count rows;"no observations"];
  .model._design[t rows;ycol;xs;terms;flags]
 };
.model._design:{[t;ycol;xs;terms;flags]
  n:count t;
  names:`symbol$(); data:(); slices:(); factors:(); levels:names!();
  if[flags`add_const;
    names,:`Intercept; data,:enlist n#1f;
    slices,:enlist enlist 0; factors,:enlist `symbol$()];
  i:0;
  while[i<count xs;
    col:xs i; v:t col; start:count names;
    $[(type v) in 0 1 10 11h;
      [enc:.model._encode[col;v;.model._missing v;flags`drop_first];
       levels[col]:enc 0; names,:enc 1; data,:enc 2];
      [names,:col; data,:enlist `float$v]];
    slices,:enlist start+til (count names)-start;
    factors,:enlist enlist col;
    i+:1];
  .model.validate[(count names)=count distinct names;"duplicate coefficient name"];
  X:$[count data;flip data;n#enlist `float$()];
  `X`y`names`const_idx`levels`term_slices`term_factors!(X;`float$t ycol;names;$[flags`add_const;0;0N];levels;terms!slices;terms!factors)
 };

.model._const_idx:{[idx;n]
  if[idx~0N;:0N];
  .model.validate[.opt._is_fin_int idx;"const_idx must be an integer or 0N"];
  .model.validate[idx within 0,n-1;"const_idx out of range"];
  `long$idx
 };
/ Dividing by the column's largest magnitude keeps sums and squares in range.
.model._moments:{[d;c]
  m:max abs c;
  if[0f=m;:0 0f];
  y:c%m;
  m*(avg y;$[d=1;sdev y;dev y])
 };
.model.standardize:{[X;opts]
  A:.la._check_rect_finite[X;"expected a numeric matrix"];
  o:.la._parse_opts[opts;`ddof`const_idx`demean!(1;0N;1b)];
  dm:.la._check_bool[o`demean;"demean"];
  d:o`ddof;
  .model.validate[.opt._is_fin_int d;"ddof must be an integer"];
  .model.validate[(d in 0 1) and d<count A;"ddof must be 0 or 1 and less than nobs"];
  n:count first A;
  idx:.model._const_idx[o`const_idx;n];
  mom:flip .model._moments[d] each flip A;
  sc:mom 1;
  mu:$[dm;mom 0;n#0f];
  if[null idx;idx:first where sc=0f];
  if[not null idx;mu[idx]:0f;sc[idx]:1f];
  .model.validate[all sc>0f;"multiple or unprotected constant columns"];
  `mean`scale`const_idx`demean`ddof`X!(mu;sc;idx;dm;`long$d;(A-\:mu)%\:sc)
 };
.model._transform:{[tr;n]
  .model._require[tr;`mean`scale`const_idx];
  mu:.model._vector[tr`mean;n];
  sc:.model._vector[tr`scale;n];
  .model.validate[all sc>0f;"scale must be positive"];
  (mu;sc;.model._const_idx[tr`const_idx;n])
 };
.model.standardize_apply:{[tr;X]
  A:.la._check_rect_finite[X;"expected a numeric matrix"];
  (mu;sc;idx):.model._transform[tr;count first A];
  (A-\:mu)%\:sc
 };
.model.unstandardize_params:{[tr;params]
  (mu;sc;idx):.model._transform[tr;count params];
  beta:.model._vector[params;count params]%sc;
  if[not null idx;beta[idx]-:sum beta*mu];
  beta
 };
