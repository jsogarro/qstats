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
  d:(n-p)-1f;
  `aic`bic`hqic`aicc!(2f*p;p*log n;2f*p*log log n;$[d>0f;2f*p*n%d;0w])
 };

.model.ic:{[llf;nobs;k]
  .model.validate[.dist._is_finite_scalar llf;"llf must be finite"];
  .model._penalties[nobs;k]-2f*llf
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
