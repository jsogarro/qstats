/ distributions.q — Probability Distributions for qstats
/ qstats: Statistical Testing & Diagnostics for Q/kdb+
/ License: MIT
/ Namespace: .dist

/=============================================================================
/ INPUT VALIDATION
/=============================================================================

/ @desc Validate distribution parameters and raise signal on violation
/ @param check:boolean — condition that must be true
/ @param msg:string — error message if check fails
.dist.validate:{[check;msg]
  if[not check; '"invalid_arg: ",msg];
 };

/ @desc Check that v is a finite positive numeric scalar (delegates to .special).
.dist._is_pos_finite:{[v] .special._is_pos_finite v};

/ @desc Check that v is a finite numeric scalar (rejects nulls, +-0w, +-0W/0Wi/0Wh, vectors).
.dist._is_finite_scalar:{[v]
  t:type v;
  if[not (0>t) and (abs t) within 5 9h; :0b];
  if[null v; :0b];
  if[(-7h=t) and 0W=abs v; :0b];
  if[(-6h=t) and 0Wi=abs v; :0b];
  if[(-5h=t) and 0Wh=abs v; :0b];
  0w>abs "f"$v
 };

/ @desc Check that v is a numeric scalar or 1-D numeric vector (including empty lists).
.dist._is_num_arg:{[v] .special._is_num_arg v};

/ @desc Validate sample count n is a finite non-negative integer.
.dist._validate_n:{[nn]
  .dist.validate[(-7h=type nn)|(-6h=type nn);"n must be integer type"];
  .dist.validate[(nn>=0) and (not nn~0W) and not nn~0Wi;"n must be non-negative and finite"];
 };

/ @desc Normal probability density function
/ @param xx:float — input value(s)
/ @param mu:float — mean
/ @param sigma:float — standard deviation (> 0)
/ @return float — PDF value(s)
.dist.dnorm:{[xx;mu;sigma]
  .dist.validate[sigma>0f;"sigma must be positive"];
  z:(xx-mu)%sigma;
  coef:1f%(sigma*sqrt 2*.special.PI);
  coef*exp neg 0.5*z*z
 };

/ Subtract same-sign integers before rounding either operand to binary64.
.dist._standardize:{[x;mu;sigma]
  tx:type x;
  tm:type mu;
  sf:"f"$sigma;
  $[(tx in -5 -6 -7h) and (tm in -5 -6 -7h) and ((x>=0)=(mu>=0));
    ("f"$((`long$x)-`long$mu))%sf;
    (tx in -5 -6 -7h) and (tm in -8 -9h) and (9e18>abs mu) and ((`long$x)>=0)=(mu>=0f);
    [mi:`long$mu; (("f"$((`long$x)-mi))+("f"$mi)-"f"$mu)%sf];
    (tx in -8 -9h) and (tm in -5 -6 -7h) and (9e18>abs x) and (x>=0f)=(`long$mu)>=0;
    [xi:`long$x; (("f"$(xi-`long$mu))+("f"$x)-"f"$xi)%sf];
    [xf:"f"$x; mf:"f"$mu; d:xf-mf; $[0w=abs d; (xf%sf)-mf%sf; d%sf]]]
 };

/ @desc Scalar normal CDF via shared Cody (1969) rational Chebyshev erfc in .special
/ @param x:float — scalar input value
/ @param mu:float — mean
/ @param sigma:float — standard deviation (> 0)
/ @return float — CDF value
.dist._pnorm_scalar:{[x;mu;sigma]
  if[null x; :0n];
  isg:.special._inf_sign x;
  if[0f<>isg; :$[isg>0f;1f;0f]];
  z:.dist._standardize[x;mu;sigma];
  if[z=0w; :1f];
  if[z=-0w; :0f];
  az:abs z;
  y:az%.special._SQRT2;
  if[y<=0.46875;
    e:.special._erf_small y;
    :$[z<0f; 0.5-0.5*e; 0.5+0.5*e]];
  / At |z| >= 38.5, 0.5*erfc(|z|/sqrt 2) underflows below binary64 min subnormal (2^-1075).
  / Splitting az at 1/16 ensures z16^2 is exact in binary64, avoiding tail-exponent cancellation.
  if[az>=38.5; :$[z<0f; 0f; 1f]];
  z16:(floor 16f*az)%16f;
  ex:(exp neg 0.5*z16*z16)*exp neg 0.5*(az-z16)*az+z16;
  erfc_y:ex*.special._erfcx_pos y;
  $[z<0f; 0.5*erfc_y; 1f-0.5*erfc_y]
 };

/ @desc Normal cumulative distribution function via Cody rational erfc
/ @param xx:float — input value(s)
/ @param mu:float — mean (finite scalar)
/ @param sigma:float — standard deviation (finite positive scalar)
/ @return float — CDF value(s)
.dist.pnorm:{[xx;mu;sigma]
  .dist.validate[.dist._is_num_arg xx;"x must be a numeric scalar or 1-D numeric vector"];
  .dist.validate[.dist._is_finite_scalar mu;"mu must be finite"];
  .dist.validate[.dist._is_pos_finite sigma;"sigma must be finite and positive"];
  if[0>type xx; :.dist._pnorm_scalar[xx;mu;sigma]];
  if[0=count xx; :`float$()];
  .dist._pnorm_scalar[;mu;sigma] each xx
 };

.dist._qnorm_one:{[p;mf;sf]
  .dist.validate[not .la._has_int_inf p;"p must be in (0,1)"];
  pf:"f"$p;
  .dist.validate[(not null pf) and (pf>0f) and (1f-pf)>0f;"p must be in (0,1)"];
  if[0f=pf-0.5; :mf];
  z:neg .special._SQRT2*.special._erfcinv_scalar 2f*pf;
  v:sf*z;
  $[0w=abs v; 2f*((0.5*mf)+(0.5*sf)*z); mf+v]
 };

/ @desc Normal quantile function via refined .special.erfcinv (scalar)
/ @param p:float — probability (0 < p < 1)
/ @param mu:float — mean (finite scalar)
/ @param sigma:float — standard deviation (finite positive scalar)
/ @return float — quantile value
.dist.qnorm_scalar:{[p;mu;sigma]
  .dist.validate[(0>type p) and (abs type p) within 5 9h;"p must be in (0,1)"];
  .dist.validate[.dist._is_finite_scalar mu;"mu must be finite"];
  .dist.validate[.dist._is_pos_finite sigma;"sigma must be finite and positive"];
  .dist._qnorm_one[p;"f"$mu;"f"$sigma]
 };

/ @desc Normal quantile function via .special.erfcinv
/ @param pp:float — probability (0 < p < 1) - scalar or 1-D numeric vector
/ @param mu:float — mean (finite scalar)
/ @param sigma:float — standard deviation (finite positive scalar)
/ @return float|float[] — quantile value(s)
.dist.qnorm:{[pp;mu;sigma]
  .dist.validate[.dist._is_num_arg pp;"p must be a numeric scalar or 1-D numeric vector"];
  .dist.validate[.dist._is_finite_scalar mu;"mu must be finite"];
  .dist.validate[.dist._is_pos_finite sigma;"sigma must be finite and positive"];
  if[0>type pp; :.dist._qnorm_one[pp;"f"$mu;"f"$sigma]];
  if[0=count pp; :`float$()];
  .dist._qnorm_one[;"f"$mu;"f"$sigma] each pp
 };

/ @desc Normal random variates via Box-Muller transform
/ @param nn:long — number of samples (>= 0)
/ @param mu:float — mean
/ @param sigma:float — standard deviation (> 0)
/ @return float[] — random samples
.dist.rnorm:{[nn;mu;sigma]
  .dist.validate[nn>=0;"n must be non-negative"];
  .dist.validate[(-7h=type nn)|(-6h=type nn);"n must be integer type"];
  .dist.validate[sigma>0f;"sigma must be positive"];
  / Generate ceil(nn/2) pairs, use both variates to halve trig cost
  npairs:ceiling[nn%2];
  u1:npairs?1f;
  u2:npairs?1f;
  r:sqrt neg 2f*log u1;
  theta:2f*.special.PI*u2;
  z1:r*cos theta;
  z2:r*sin theta;
  zz:nn#(z1,z2);  / Interleave and truncate to nn
  mu+sigma*zz
 };

/=============================================================================
/ CHI-SQUARED DISTRIBUTION
/=============================================================================

/ @desc Chi-squared probability density function
/ @param xx:float — input value(s) (>= 0)
/ @param df:float — degrees of freedom (> 0)
/ @return float — PDF value(s)
.dist.dchisq:{[xx;df]
  .dist.validate[.dist._is_pos_finite df;"df must be finite and positive"];
  a:df%2f;
  / Compute log PDF for positive x
  t1:(a-1f)*log xx;
  t2:xx%2f;
  t3:a*log 2f;
  t4:.special.lgamma a;
  lnf:((t1-t2)-t3)-t4;
  / Handle x=0 edge case
  edge_val:$[df>2f;0f;$[df=2f;0.5;0w]];
  ?[xx<=0f;edge_val;exp lnf]
 };

/ @desc Chi-squared cumulative distribution function
/ @param xx:float — input value(s) (>= 0)
/ @param df:float — degrees of freedom (0 < df < 0w, finite)
/ @return float — CDF value(s)
.dist.pchisq:{[xx;df]
  .dist.validate[.dist._is_pos_finite df;"df must be finite and positive"];
  a:df%2f;
  .special.gammainc[a;] each xx%2f
 };

/ @desc Chi-squared quantile function via safeguarded Halley's method in log(x)
/ @param p:float — probability (0 < p < 1)
/ @param df:float — degrees of freedom (0 < df < 0w, finite)
/ @return float — quantile value
.dist.qchisq_scalar:{[p;df]
  .dist.validate[$[(0>type p) and (abs type p) within 5 9h; (p>0f) and (1f-p)>0f; 0b];"p must be in (0,1)"];
  .dist.validate[.dist._is_pos_finite df;"df must be finite and positive"];
  dff:"f"$df;
  a:dff%2f;
  if[a<=0f; :0f];
  z:.dist.qnorm_scalar[p;0f;1f];
  c:(2f%9f)%dff;
  wh:(1f-c)+z*sqrt c;
  if[dff>=1e12; :dff*xexp[wh;3]];
  ln2:log 2f;
  y0:ln2+((log p)+.special._lgamma1p a)%a;
  if[(a<1f) and y0<-745.1332191019411; :0f];
  lga:.special.lgamma a;
  y:$[(dff>=2f) and wh>0f; log dff*xexp[wh;3]; y0];
  cdf_diff:{[a;p;x] pq:.special._gammainc_pq[a;0.5*x]; $[p<=0.5; (pq 0)-p; (1f-p)-pq 1]};
  hw:1f&4f%sqrt dff;
  lo:y-hw;
  hi:y+hw;
  bk:0;
  while[(bk<60) and (cdf_diff[a;p;exp lo]>=0f) and lo>-745f;
    lo:-745f|lo-2f*hw; hw*:2f; bk+:1];
  hw2:1f&4f%sqrt dff;
  bk:0;
  while[(bk<60) and (cdf_diff[a;p;exp hi]<=0f) and hi<709f;
    hi:709f&hi+2f*hw2; hw2*:2f; bk+:1];
  / Solve g(y) = P(a, e^y/2) - p = 0 (or (1-p) - Q for p > 0.5);
  / g'(y) = x f(x), g''(y)/g'(y) = a - x/2
  ii:0; maxiter:80; tol:1e-12&1e-10%sqrt dff;
  while[(ii<maxiter) and (hi-lo)>tol;
    x:exp y;
    fx:cdf_diff[a;p;x];
    if[(abs fx)<=1e-13*p&1f-p; :x];
    $[fx<0f; lo:y; hi:y];
    gp:exp ((a*(y-ln2))-0.5*x)-lga;
    u:$[gp>1e-300; fx%gp; 0n];
    ny:$[(not null u) and (abs u)<hi-lo;
      [hd:1f-0.5*u*(a-0.5*x);
       dy:$[(hd>0.25) and hd<4f; u%hd; u];
       y-dy];
      0n];
    used_halley:(not null ny) and (ny>lo) and ny<hi;
    if[not used_halley; ny:0.5*lo+hi];
    if[used_halley and ((abs u)<=tol) and (abs ny-y)<=tol; :exp ny];
    y:ny;
    ii+:1];
  exp y
 };
.dist.qchisq:{[pp;df]
  .dist.validate[.dist._is_pos_finite df;"df must be finite and positive"];
  if[0=count pp; :`float$()];
  .dist.qchisq_scalar[;df] each pp
 };

/ @desc Chi-squared random variates via gamma(shape=df/2, rate=1/2)
/ @param nn:long — number of samples (>= 0)
/ @param df:float — degrees of freedom (0 < df < 0w, finite)
/ @return float[] — random samples
.dist.rchisq:{[nn;df]
  .dist._validate_n nn;
  .dist.validate[.dist._is_pos_finite df;"df must be finite and positive"];
  if[nn=0; :`float$()];
  dff:"f"$df;
  if[dff=1f; z:.dist.rnorm[nn;0f;1f]; :z*z];
  if[dff=2f; :.dist.rexp[nn;0.5]];
  a:dff%2f;
  if[a<=0f; :nn#0f];
  .dist.rgamma[nn;a;0.5]
 };

/ Log chi-squared variates without linear underflow when df < 2.
.dist._log_rchisq:{[nn;df]
  if[df>=2f; :log .dist.rchisq[nn;df]];
  a:("f"$df)%2f;
  if[a<=0f; :nn#neg 0w];
  ((log 2f)+log .dist.rgamma[nn;a+1f;1f])-(.dist.rexp[nn;1f])%a
 };

/=============================================================================
/ STUDENT'S T-DISTRIBUTION
/=============================================================================

/ @desc Student's t probability density function
/ @param xx:float — input value(s)
/ @param df:float — degrees of freedom (> 0)
/ @return float — PDF value(s)
.dist.dt:{[xx;df]
  .dist.validate[df>0f;"df must be positive"];
  / Compute log-gamma ratio in log domain to avoid precision loss
  log_gamma_ratio:(.special.lgamma (df+1f)%2f) - .special.lgamma df%2f;
  coef:(exp log_gamma_ratio)%(sqrt df*.special.PI);
  coef*xexp[1f+(xx*xx)%df;(neg df+1f)%2f]
 };

/ @desc Student's t cumulative distribution function
/ @param xx:float — input value(s)
/ @param df:float — degrees of freedom (> 0)
/ @return float — CDF value(s)
.dist.pt:{[xx;df]
  .dist.validate[df>0f;"df must be positive"];
  / Both beta arguments come straight from the division: 1-z rounds away w when |x| << sqrt df.
  dd:df+xx*xx;
  tail:0.5*.special.betainc_xy[;;df%2f;0.5]'[df%dd;(xx*xx)%dd];
  ?[xx<0;tail;1f-tail]
 };

/ Lower-tail quantile x<0 with pt[x;df]=q for 0<q<0.5. Brackets the root by
/ doubling, then runs Newton steps kept inside the bracket (rtsafe); a step that
/ leaves the bracket or fails to halve the previous one is replaced by a
/ geometric bisection, so a poor derivative (heavy tails, tiny q) cannot stall it.
.dist._qt_lower:{[q;df]
  hi:0f;
  lo:-1f;
  while[q<=.dist.pt[lo;df]; hi:lo; lo*:2f];
  x:$[hi=0f;lo%2f;neg sqrt lo*hi];
  dxold:hi-lo;
  dx:dxold;
  ii:0;
  while[(ii<200) and (1e-15*abs x)<dx;
    fx:.dist.pt[x;df]-q;
    $[fx>0f;hi:x;lo:x];
    fpx:.dist.dt[x;df];
    xn:x-fx%fpx;
    $[(fpx>0f) and (xn>lo) and (xn<hi) and (abs xn-x)<0.5*dxold;
      [dxold:dx; dx:abs xn-x];
      [xn:$[hi=0f;lo%2f;neg sqrt lo*hi]; dxold:dx; dx:abs xn-x]];
    x:xn;
    ii+:1];
  x
 };

/ @desc Student's t quantile function, safeguarded Newton on the smaller tail
/ @param pp:float — probability (0 < p < 1)
/ @param df:float — degrees of freedom (> 0)
/ @return float — quantile value(s)
.dist.qt_scalar:{[p;df]
  .dist.validate[(p>0f)&p<1f;"p must be in (0,1)"];
  .dist.validate[df>0f;"df must be positive"];
  if[p=0.5; :0f];
  / Smaller tail: 1-p is exact for p>=0.5 and keeps the relative precision of tiny tails.
  $[p<0.5; .dist._qt_lower[p;df]; neg .dist._qt_lower[1f-p;df]]
 };
.dist.qt:{[pp;df] .dist.qt_scalar[;df] each pp};

/ @desc Student's t random variates via ratio method
/ @param nn:long — number of samples (>= 0)
/ @param df:float — degrees of freedom (0 < df < 0w, finite)
/ @return float[] — random samples
.dist.rt:{[nn;df]
  .dist._validate_n nn;
  .dist.validate[.dist._is_pos_finite df;"df must be finite and positive"];
  if[nn=0; :`float$()];
  z:.dist.rnorm[nn;0f;1f];
  $[df<2f; z*exp -0.5*(.dist._log_rchisq[nn;df])-log df; z%sqrt (.dist.rchisq[nn;df])%df]
 };

/=============================================================================
/ F-DISTRIBUTION
/=============================================================================

/ @desc F-distribution probability density function
/ @param xx:float — input value(s) (>= 0)
/ @param df1:float — numerator degrees of freedom (> 0)
/ @param df2:float — denominator degrees of freedom (> 0)
/ @return float — PDF value(s)
.dist.df:{[xx;df1;df2]
  .dist.validate[df1>0f;"df1 must be positive"];
  .dist.validate[df2>0f;"df2 must be positive"];
  a:df1%2f;
  b:df2%2f;
  lnbeta:(.special.lgamma a)+(.special.lgamma b)-.special.lgamma a+b;
  / F PDF log form: a*log(d1) + b*log(d2) + (a-1)*log(x) - (a+b)*log(d1*x+d2) - log(Beta(a,b))
  t1:a*log df1;
  t2:b*log df2;
  / Handle x^(a-1) term: when a=1 and x=0, lim x→0+ x^0 = 1, so log term = 0
  t3:?[(a=1f) & xx=0f; 0f; (a-1f)*log xx];
  t4:(a+b)*log (df1*xx)+df2;
  lnf:((t1+t2)+t3)-(t4+lnbeta);
  exp lnf
 };

/ @desc F-distribution cumulative distribution function
/ @param xx:float — input value(s) (>= 0)
/ @param df1:float — numerator degrees of freedom (> 0)
/ @param df2:float — denominator degrees of freedom (> 0)
/ @return float — CDF value(s)
.dist.pf:{[xx;df1;df2]
  .dist.validate[df1>0f;"df1 must be positive"];
  .dist.validate[df2>0f;"df2 must be positive"];
  dd:(df1*xx)+df2;
  .special.betainc_xy[;;df1%2f;df2%2f]'[(df1*xx)%dd;df2%dd]
 };

/ @desc F-distribution quantile function via Newton-Raphson
/ @param pp:float — probability (0 < p < 1)
/ @param df1:float — numerator degrees of freedom (> 0)
/ @param df2:float — denominator degrees of freedom (> 0)
/ @return float — quantile value(s)
.dist.qf_scalar:{[p;df1;df2]
  .dist.validate[(p>0f)&p<1f;"p must be in (0,1)"];
  .dist.validate[df1>0f;"df1 must be positive"];
  .dist.validate[df2>0f;"df2 must be positive"];
  / Bracket [lo, hi] containing the quantile. pf is monotone on (0, inf).
  / The earlier impl used unsafeguarded Newton-Raphson which diverged for tail
  / probabilities (e.g. p=0.95 at df=(5,10)) because pdf collapses in the tails
  / and the step x - fx/fpx overshoots into negative territory, returning 0n.
  lo:1e-12f;
  hi:1e6f;
  bk:0;
  while[(bk<10) and .dist.pf[hi;df1;df2]<p;
    hi*:100f;
    bk+:1];
  / Initial guess from chi-sq ratio; fall back to bracket midpoint if outside.
  x:(.dist.qchisq_scalar[p;df1]%df1)%.dist.qchisq_scalar[1f-p;df2]%df2;
  if[(x<=lo) or x>=hi; x:0.5*lo+hi];
  / Safeguarded Newton-Raphson: accept Newton step only if it stays inside the
  / current bracket; otherwise bisect. Bisection guarantees convergence;
  / Newton accelerates near the root.
  i:0; maxiter:80; tol:1e-12;
  while[(i<maxiter) and (hi-lo)>tol;
    fx:.dist.pf[x;df1;df2]-p;
    if[tol>abs fx; :x];
    $[fx<0f; lo:x; hi:x];
    fpx:.dist.df[x;df1;df2];
    nx:x-fx%fpx;
    x:$[(not null nx) and (nx>lo) and nx<hi; nx; 0.5*lo+hi];
    i+:1];
  x
 };
.dist.qf:{[pp;df1;df2] .dist.qf_scalar[;df1;df2] each pp};

/ @desc F-distribution random variates via ratio of chi-squareds
/ @param nn:long — number of samples (>= 0)
/ @param df1:float — numerator degrees of freedom (0 < df1 < 0w, finite)
/ @param df2:float — denominator degrees of freedom (0 < df2 < 0w, finite)
/ @return float[] — random samples
.dist.rf:{[nn;df1;df2]
  .dist._validate_n nn;
  .dist.validate[.dist._is_pos_finite df1;"df1 must be finite and positive"];
  .dist.validate[.dist._is_pos_finite df2;"df2 must be finite and positive"];
  if[nn=0; :`float$()];
  $[(df1<2f) and df2<2f;
    [d1:"f"$df1; d2:"f"$df2; a1:d1%2f; a2:d2%2f; s:d1&d2;
     gdiff:((log .dist.rgamma[nn;a1+1f;1f])-log d1)-((log .dist.rgamma[nn;a2+1f;1f])-log d2);
     ediff:2f*(((.dist.rexp[nn;1f])*s%d2)-(.dist.rexp[nn;1f])*s%d1)%s;
     exp gdiff+ediff];
    (df1<2f) or df2<2f;
    exp ((.dist._log_rchisq[nn;df1])-log df1)-(.dist._log_rchisq[nn;df2])-log df2;
    (.dist.rchisq[nn;df1]%df1)%.dist.rchisq[nn;df2]%df2]
 };

/=============================================================================
/ UNIFORM DISTRIBUTION
/=============================================================================

/ @desc Uniform probability density function
/ @param xx:float — input value(s)
/ @param a:float — lower bound
/ @param b:float — upper bound (> a)
/ @return float — PDF value(s)
.dist.dunif:{[xx;a;b]
  .dist.validate[b>a;"b must be greater than a"];
  ?[(xx>=a)&xx<=b;1f%(b-a);0f]
 };

/ @desc Uniform cumulative distribution function
/ @param xx:float — input value(s)
/ @param a:float — lower bound
/ @param b:float — upper bound (> a)
/ @return float — CDF value(s)
.dist.punif:{[xx;a;b]
  .dist.validate[b>a;"b must be greater than a"];
  ?[xx<a;0f;?[xx>b;1f;(xx-a)%(b-a)]]
 };

/ @desc Uniform quantile function
/ @param pp:float — probability (0 <= p <= 1)
/ @param a:float — lower bound
/ @param b:float — upper bound (> a)
/ @return float — quantile value(s)
.dist.qunif:{[pp;a;b]
  .dist.validate[all (pp>=0f)&pp<=1f;"p must be in [0,1]"];
  .dist.validate[b>a;"b must be greater than a"];
  a+pp*(b-a)
 };

/ @desc Uniform random variates
/ @param nn:long — number of samples (>= 0)
/ @param a:float — lower bound
/ @param b:float — upper bound (> a)
/ @return float[] — random samples
.dist.runif:{[nn;a;b]
  .dist.validate[nn>=0;"n must be non-negative"];
  .dist.validate[(-7h=type nn)|(-6h=type nn);"n must be integer type"];
  .dist.validate[b>a;"b must be greater than a"];
  a+(b-a)*nn?1f
 };

/=============================================================================
/ Wave 7 distributions: beta, gamma, binomial, Poisson, exponential.
/ Parameter names `aa`/`bb` (etc.) avoid clashes with q builtins. Quantile
/ functions follow the scalar/vector dispatch pattern from Waves 1-2.
/=============================================================================

/=============================================================================
/ BETA DISTRIBUTION
/=============================================================================

/ Beta PDF: x^(a-1) (1-x)^(b-1) / B(a, b)
.dist.dbeta:{[xx;aa;bb]
  .dist.validate[(aa>0f) and bb>0f;"alpha and beta must be positive"];
  / Log space to avoid overflow for extreme params
  lnbeta:(.special.lgamma aa)+(.special.lgamma bb)-.special.lgamma aa+bb;
  lnf:((aa-1f)*log xx)+((bb-1f)*log 1f-xx)-lnbeta;
  exp lnf
 };

/ Beta CDF: I_x(a, b), the regularized incomplete beta function.
.dist.pbeta:{[xx;aa;bb]
  .dist.validate[(aa>0f) and bb>0f;"alpha and beta must be positive"];
  .special.betainc[;aa;bb] each xx
 };

/ Beta quantile. Safeguarded Newton-Raphson with bisection fallback on [0, 1].
.dist.qbeta_scalar:{[p;aa;bb]
  .dist.validate[(p>0f) and p<1f;"p must be in (0, 1)"];
  .dist.validate[(aa>0f) and bb>0f;"alpha and beta must be positive"];
  lo:1e-15;
  hi:1f-1e-15;
  / Mean as initial guess
  x:aa%aa+bb;
  if[(x<=lo) or x>=hi; x:0.5*lo+hi];
  i:0; maxiter:80; tol:1e-13;
  while[(i<maxiter) and (hi-lo)>tol;
    fx:.special.betainc[x;aa;bb]-p;
    if[tol>abs fx; :x];
    $[fx<0f; lo:x; hi:x];
    fpx:.dist.dbeta[x;aa;bb];
    nx:x-fx%fpx;
    x:$[(not null nx) and (nx>lo) and nx<hi; nx; 0.5*lo+hi];
    i+:1];
  x
 };
.dist.qbeta:{[pp;aa;bb] .dist.qbeta_scalar[;aa;bb] each pp};

/ Beta random variates via ratio Y1 / (Y1 + Y2), Y1 ~ Gamma(a, 1), Y2 ~ Gamma(b, 1).
.dist.rbeta:{[nn;aa;bb]
  .dist.validate[nn>=0;"n must be non-negative"];
  .dist.validate[(-7h=type nn)|(-6h=type nn);"n must be integer type"];
  .dist.validate[(aa>0f) and bb>0f;"alpha and beta must be positive"];
  y1:.dist.rgamma[nn;aa;1f];
  y2:.dist.rgamma[nn;bb;1f];
  y1%y1+y2
 };

/=============================================================================
/ GAMMA DISTRIBUTION (shape-rate parameterisation)
/=============================================================================

/ Gamma PDF (shape a, rate b): b^a / Gamma(a) * x^(a-1) * exp(-b*x).
.dist.dgamma:{[xx;aa;bb]
  .dist.validate[(aa>0f) and bb>0f;"alpha and beta must be positive"];
  lnf:((aa*log bb)-.special.lgamma aa)+((aa-1f)*log xx)-bb*xx;
  exp lnf
 };

/ Gamma CDF: P(a, b*x), the lower regularized incomplete gamma.
.dist.pgamma:{[xx;aa;bb]
  .dist.validate[(aa>0f) and bb>0f;"alpha and beta must be positive"];
  .special.gammainc[aa;] each bb*xx
 };

/ Gamma quantile. Safeguarded Newton-Raphson with bisection fallback (same
/ shape as qf_scalar) because naive NR diverges in the tails. Initial guess
/ via Wilson-Hilferty: x_init = a/b * (1 - 1/(9a) + z*sqrt(1/(9a)))^3.
.dist.qgamma_scalar:{[p;aa;bb]
  .dist.validate[(p>0f) and p<1f;"p must be in (0, 1)"];
  .dist.validate[(aa>0f) and bb>0f;"alpha and beta must be positive"];
  lo:1e-15;
  hi:1e6*aa%bb;
  bk:0;
  while[(bk<10) and .special.gammainc[aa;bb*hi]<p;
    hi*:100f;
    bk+:1];
  / Wilson-Hilferty initial guess (matches qchisq's pattern)
  z:.dist.qnorm[p;0f;1f];
  c:1f%9f*aa;
  wh_factor:(1f-c)+z*sqrt c;
  x:(aa%bb)*wh_factor xexp 3;
  if[(x<=lo) or x>=hi; x:0.5*lo+hi];
  i:0; maxiter:80; tol:1e-12;
  while[(i<maxiter) and (hi-lo)>tol;
    fx:.special.gammainc[aa;bb*x]-p;
    if[tol>abs fx; :x];
    $[fx<0f; lo:x; hi:x];
    fpx:.dist.dgamma[x;aa;bb];
    nx:x-fx%fpx;
    x:$[(not null nx) and (nx>lo) and nx<hi; nx; 0.5*lo+hi];
    i+:1];
  x
 };
.dist.qgamma:{[pp;aa;bb] .dist.qgamma_scalar[;aa;bb] each pp};

/ Gamma random variates via Marsaglia-Tsang (2000) for alpha >= 1; for
/ alpha < 1 use the shape-boost X * U^(1/alpha) with X ~ Gamma(alpha+1).
.dist.rgamma_scalar:{[aa;bb]
  aaf:"f"$aa; bbf:"f"$bb;
  $[aaf<1f;
    [g_boost:.dist.rgamma_scalar[aaf+1f;1f];
     u:first 1?1f;
     (g_boost*xexp[u;1f%aaf])%bbf];
    aaf>=1e15;
    [d:aaf-1f%3f;
     sd:sqrt d;
     z:first .dist.rnorm[1;0f;1f];
     uz:z%3f;
     0f|((d%bbf)+z*sd%bbf)+((uz*uz)%bbf)*3f+uz%sd];
    [d:aaf-1f%3f;
     c:1f%3f*sqrt d;
     accepted:0b;
     result:0f;
     while[not accepted;
       z:first .dist.rnorm[1;0f;1f];
       cz:c*z;
       if[cz>-1f;
         vm1:cz*3f+cz*3f+cz;
         vv:1f+vm1;
         u:first 1?1f;
         l1p_m1:$[1e-4>abs vm1;
           neg vm1*vm1*0.5+vm1*(-1f%3f)+0.25*vm1;
           (log vv)-vm1];
         if[(log u)<(0.5*z*z)+d*l1p_m1;
           accepted:1b;
           result:d*vv]]];
     result%bbf]]
 };
.dist.rgamma:{[nn;aa;bb]
  .dist._validate_n nn;
  .dist.validate[.dist._is_pos_finite[aa] and .dist._is_pos_finite bb;"alpha and beta must be finite and positive"];
  if[nn=0; :`float$()];
  .dist.rgamma_scalar[;bb] each nn#aa
 };

/=============================================================================
/ BINOMIAL DISTRIBUTION
/=============================================================================

/ Stirling's approximation error log(n!) - (n*log(n) - n + 0.5*log(2*pi*n)) for n > 64.
/ Uses reciprocal powers r = 1/n so n up to DBL_MAX never overflows n*n.
.dist._stirlerr:{[n]
  r:1f%n;
  r2:r*r;
  r*((1f%12f)-r2*((1f%360f)-r2*((1f%1260f)-r2*((1f%1680f)-r2%1188f))))
 };

/ Dekker/Veltkamp compensated two-product returning (hi; lo) with hi + lo = a * b.
.dist._two_prod:{[a;b]
  if[(1e295<abs a) or 1e295<abs b;
    s:$[1e295<abs a; 2f xexp -60; 1f];
    t:$[1e295<abs b; 2f xexp -60; 1f];
    r:.dist._two_prod[a*s;b*t];
    :(r[0]%(s*t); r[1]%(s*t))];
  p:a*b;
  c:134217729f;
  ca:c*a; ah:ca-ca-a; al:a-ah;
  cb:c*b; bh:cb-cb-b; bl:b-bh;
  e:((((ah*bh)-p)+(ah*bl))+(al*bh))+al*bl;
  (p;e)
 };

/ Loader's (2000) deviance term bd0(x, n*p) using compensated product n*p = np_hi + np_lo.
.dist._bd0_comp:{[x;n;p]
  tp:.dist._two_prod[n;p];
  np:tp 0; nplo:tp 1;
  if[0w=x+np; :4f*.dist._bd0_comp[0.25*x;0.25*n;p]];
  d:(x-np)-nplo;
  if[(abs d)<0.1*x+np;
    v:d%x+np;
    s:d*v;
    if[0f=s; :0f];
    e:2f*x*v;
    v2:v*v;
    j:1;
    while[j<1000;
      e*:v2;
      s1:s+e%(2*j)+1;
      if[0f=s1-s; :s1];
      s:s1;
      j+:1];
    :s];
  r:x%np;
  lr:$[0w=r; (log x)-log np; log r];
  (x*lr)-d
 };

/ Binomial PMF in log space: C(n, k) * p^k * (1-p)^(n-k).
/ Point mass at k = 0 when p = 0 and at k = n when p = 1; 0f outside integer support [0, n].
/ Uses Loader's (2000) Stirling-deviance saddlepoint formula when min(k, n-k) > 64.
.dist.dbinom:{[kk;nn;pp]
  .dist.validate[.dist._is_num_arg kk;"k must be a numeric scalar or 1-D numeric vector"];
  nf:$[.dist._is_finite_scalar nn; "f"$nn; 0n];
  pf:$[.dist._is_finite_scalar pp; "f"$pp; 0n];
  / Every IEEE-754 float64 >= 2^52 (4503599627370496f) is an exact integer; floor overflows long above 2^63-1.
  .dist.validate[(not null nf) and (nf>=0f) and ((0f<=nf-4503599627370496f) or 0f=nf-floor nf);"n must be a finite non-negative integer"];
  .dist.validate[(not null pf) and (pf>=0f) and 0f<=1f-pf;"p must be in [0, 1]"];
  if[(0<=type kk) and 0=count kk; :`float$()];
  has_nl:((type nn) in -5 -6 -7h) or 0f>nf-9223372036854775808f;
  nl:$[(type nn) in -5 -6 -7h; `long$nn; has_nl; `long$nf; 0N];
  log1m:$[pf<1e-4; (neg pf)*1f+pf*(0.5+pf*((1f%3f)+0.25*pf)); log 1f-pf];
  eval_k:{[has_nl;nl;nf;pf;log1m;x]
    if[null x; :0n];
    t:type x;
    if[((-7h=t) and 0W=abs x) or ((-6h=t) and 0Wi=abs x) or ((-5h=t) and 0Wh=abs x); :0f];
    if[t in -5 -6 -7h;
      xl:`long$x;
      if[xl<0; :0f];
      if[has_nl;
        if[xl>nl; :0f];
        if[pf=0f; :$[xl=0;1f;0f]];
        if[0f=1f-pf; :$[xl=nl;1f;0f]];
        kf:"f"$xl; rem:"f"$nl-xl];
      if[not has_nl;
        if[pf=0f; :$[xl=0;1f;0f]];
        if[0f=1f-pf; :0f];
        kf:"f"$xl; rem:nf-kf]];
    if[not t in -5 -6 -7h;
      kf:"f"$x;
      if[(0w=abs kf) or (kf<0f) or not (0f<=kf-4503599627370496f) or 0f=kf-floor kf; :0f];
      if[has_nl;
        if[not 0f>kf-9223372036854775808f; :0f];
        xl:`long$kf;
        if[xl>nl; :0f];
        if[pf=0f; :$[xl=0;1f;0f]];
        if[0f=1f-pf; :$[xl=nl;1f;0f]];
        rem:"f"$nl-xl];
      if[not has_nl;
        if[not 0f<=nf-kf; :0f];
        if[pf=0f; :$[kf=0f;1f;0f]];
        if[0f=1f-pf; :$[0f=nf-kf;1f;0f]];
        rem:nf-kf]];
    mk:kf&rem;
    lnp:$[0f=mk; (kf*log pf)+rem*log1m;
      mk<=64f; [m:`long$mk; (sum log (nf-til m)%1f+til m)+(kf*log pf)+rem*log1m];
      [se:((.dist._stirlerr nf)-.dist._stirlerr kf)-.dist._stirlerr rem;
       dv:.dist._bd0_comp[kf;nf;pf]+.dist._bd0_comp[rem;nf;1f-pf];
       lc:0.5*((log nf%nf-mk)-(log 2f*.special.PI)+log mk);
       (se-dv)+lc]];
    exp lnp
   }[has_nl;nl;nf;pf;log1m;];
  $[0>type kk; eval_k kk; eval_k each kk]
 };

/ Binomial CDF: I_{1-p}(n-k, k+1). betainc is scalar internally so we map
/ over k.
.dist.pbinom:{[kk;nn;pp]
  .dist.validate[nn>=0;"n must be non-negative"];
  .dist.validate[(pp>=0f) and pp<=1f;"p must be in [0, 1]"];
  {[nn;pp;k] .special.betainc[1f-pp;nn-k;k+1f]}[nn;pp;] each kk
 };

/ Binomial quantile via binary search on CDF.
.dist.qbinom_scalar:{[prob;nn;pp]
  .dist.validate[(prob>=0f) and prob<=1f;"prob must be in [0, 1]"];
  .dist.validate[nn>=0;"n must be non-negative"];
  if[prob=0f; :0];
  if[prob=1f; :`long$nn];
  lo:0; hi:`long$nn;
  while[lo<hi;
    mid:(lo+hi) div 2;
    $[.dist.pbinom[`float$mid;nn;pp]<prob;
      lo:mid+1;
      hi:mid]];
  lo
 };
.dist.qbinom:{[probs;nn;pp] .dist.qbinom_scalar[;nn;pp] each probs};

/ Binomial random variates: count successes in n Bernoulli trials per draw.
.dist.rbinom:{[num;nn;pp]
  .dist.validate[num>=0;"num must be non-negative"];
  .dist.validate[(-7h=type num)|(-6h=type num);"num must be integer type"];
  .dist.validate[nn>=0;"n must be non-negative"];
  .dist.validate[(pp>=0f) and pp<=1f;"p must be in [0, 1]"];
  k:`long$nn;
  u:(num*k)?1f;
  sum each (num;k)#u<pp
 };

/=============================================================================
/ POISSON DISTRIBUTION
/=============================================================================

/ Poisson PMF: lambda^k * exp(-lambda) / k!, computed in log space.
.dist.dpois:{[kk;lam]
  .dist.validate[lam>0f;"lambda must be positive"];
  lnp:((kk*log lam)-lam)-.special.lgamma 1f+kk;
  exp lnp
 };

/ Poisson CDF: Q(k+1, lambda) directly to avoid 1 - P cancellation.
.dist.ppois:{[kk;lam]
  .dist.validate[lam>0f;"lambda must be positive"];
  {[lam;k] last .special._gammainc_pq[k+1f;lam]}[lam;] each kk
 };

/ Poisson quantile via binary search. Upper bound expands until pcheck >= p.
.dist.qpois_scalar:{[p;lam]
  .dist.validate[(p>=0f) and p<=1f;"p must be in [0, 1]"];
  .dist.validate[lam>0f;"lambda must be positive"];
  if[p=0f; :0];
  / Expand `hi` until P(X <= hi) >= p
  hi:`long$ceiling 4f*lam;
  if[hi<10; hi:10];
  while[.dist.ppois[`float$hi;lam]<p;
    hi*:2];
  lo:0;
  while[lo<hi;
    mid:(lo+hi) div 2;
    $[.dist.ppois[`float$mid;lam]<p;
      lo:mid+1;
      hi:mid]];
  lo
 };
.dist.qpois:{[pp;lam] .dist.qpois_scalar[;lam] each pp};

/ Poisson random variates via Knuth's multiplicative algorithm, in log space
/ because exp neg lam underflows above lam ~745. O(lambda) per draw.
.dist.rpois_scalar:{[lam]
  k:0;
  s:0f;
  while[s<lam;
    k+:1;
    s-:log first 1?1f];
  k-1
 };
.dist.rpois:{[nn;lam]
  .dist.validate[nn>=0;"n must be non-negative"];
  .dist.validate[(-7h=type nn)|(-6h=type nn);"n must be integer type"];
  .dist.validate[lam>0f;"lambda must be positive"];
  .dist.rpois_scalar each nn#lam
 };

/=============================================================================
/ EXPONENTIAL DISTRIBUTION (rate parameterisation)
/=============================================================================

.dist.dexp:{[xx;rate]
  .dist.validate[rate>0f;"rate must be positive"];
  rate*exp neg rate*xx
 };

.dist.pexp:{[xx;rate]
  .dist.validate[rate>0f;"rate must be positive"];
  1f-exp neg rate*xx
 };

.dist.qexp:{[pp;rate]
  .dist.validate[all (pp>=0f) and pp<1f;"p must be in [0, 1)"];
  .dist.validate[rate>0f;"rate must be positive"];
  (neg log 1f-pp)%rate
 };

.dist.rexp:{[nn;rate]
  .dist.validate[nn>=0;"n must be non-negative"];
  .dist.validate[(-7h=type nn)|(-6h=type nn);"n must be integer type"];
  .dist.validate[rate>0f;"rate must be positive"];
  .dist.qexp[nn?1f;rate]
 };

/ Continuous families use scalar parameters and preserve the input shape.
.dist._params:{[a;b;positive]
  .dist.validate[.dist._is_finite_scalar a;"location or shape must be finite"];
  if[positive; .dist.validate[a>0f;"shape or mean must be positive"]];
  .dist.validate[.dist._is_pos_finite b;"scale must be positive and finite"];
 };

.dist._eval_cont:{[fn;x;a;b;positive]
  .dist._params[a;b;positive];
  .special._unary_num[{[fn;a;b;x]
    if[null x; :0n];
    inf:.special._inf_sign x;
    fn[$[0f=inf;x;inf*0w];a;b]
   }[fn;a;`float$b;];x;"x must be numeric"]
 };

.dist._quant_cont:{[fn;p;a;b;positive]
  .dist._params[a;b;positive];
  .dist.validate[.dist._is_num_arg p;"p must be numeric"];
  if[0=count p; :`float$()];
  p:`float$p;
  .dist.validate[all (p>0f) and (1f-p)>0f;"p must be in (0,1)"];
  fn[p;`float$a;`float$b]
 };

.dist._uniform:{[n]
  .dist._validate_n n;
  .la._DBL_MIN|(`long$n)?1f
 };

.dist.dlogis:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s] e:exp neg abs .dist._standardize[x;l;s]; (e%s)%(1f+e)*1f+e};x;loc;scale;0b]
 };
.dist.plogis:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s] .special._expit .dist._standardize[x;l;s]};x;loc;scale;0b]
 };
.dist.qlogis:{[p;loc;scale]
  .dist._quant_cont[{[p;l;s] l+s*.special.logit p};p;loc;scale;0b]
 };
.dist.rlogis:{[n;loc;scale] .dist.qlogis[.dist._uniform n;loc;scale]};

.dist.dcauchy:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s] z:.dist._standardize[x;l;s]; 1f%.special.PI*s*1f+z*z};x;loc;scale;0b]
 };
.dist.pcauchy:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s]
    z:.dist._standardize[x;l;s];
    $[z< -1f;(atan neg 1f%z)%.special.PI;0.5+(atan z)%.special.PI]
   };x;loc;scale;0b]
 };
.dist.qcauchy:{[p;loc;scale]
  .dist._quant_cont[{[p;l;s]
    l+(s*signum p-0.5)%tan .special.PI*p&1f-p
   };p;loc;scale;0b]
 };
.dist.rcauchy:{[n;loc;scale] .dist.qcauchy[.dist._uniform n;loc;scale]};

.dist.dlnorm:{[x;mu;sigma]
  .dist._eval_cont[{[x;m;s] $[x<=0f;0f;.dist.dnorm[log x;m;s]%x]};x;mu;sigma;0b]
 };
.dist.plnorm:{[x;mu;sigma]
  .dist._eval_cont[{[x;m;s] $[x<=0f;0f;.dist._pnorm_scalar[log x;m;s]]};x;mu;sigma;0b]
 };
.dist.qlnorm:{[p;mu;sigma] exp .dist.qnorm[p;mu;sigma]};
.dist.rlnorm:{[n;mu;sigma]
  .dist._validate_n n;
  .dist._params[mu;sigma;0b];
  exp .dist.rnorm[`long$n;mu;sigma]
 };

.dist.dweibull:{[x;shape;scale]
  .dist._eval_cont[{[x;k;s]
    if[(x<0f) or x=0w; :0f];
    if[x=0f; :$[0f>k-1f;0w;0f=k-1f;1f%s;0f]];
    ls:log s;
    lz:(log x)-ls;
    t:exp k*lz;
    if[t=0w; :0f];
    exp (((log k)-ls)+(k-1f)*lz)-t
   };x;shape;scale;1b]
 };
.dist.pweibull:{[x;shape;scale]
  .dist._eval_cont[{[x;k;s] $[x<=0f;0f;neg .special._expm1_one neg (x%s) xexp k]};x;shape;scale;1b]
 };
.dist.qweibull:{[p;shape;scale]
  .dist._quant_cont[{[p;k;s] s*(neg .special.log1p neg p) xexp 1f%k};p;shape;scale;1b]
 };
.dist.rweibull:{[n;shape;scale] .dist.qweibull[.dist._uniform n;shape;scale]};

.dist.dlaplace:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s] (0.5%s)*exp neg abs .dist._standardize[x;l;s]};x;loc;scale;0b]
 };
.dist.plaplace:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s]
    z:.dist._standardize[x;l;s];
    $[z<0f;0.5*exp z;1f-0.5*exp neg z]
   };x;loc;scale;0b]
 };
.dist.qlaplace:{[p;loc;scale]
  .dist._quant_cont[{[p;l;s] l-(s*signum p-0.5)*log 2f*p&1f-p};p;loc;scale;0b]
 };
.dist.rlaplace:{[n;loc;scale] .dist.qlaplace[.dist._uniform n;loc;scale]};

.dist.dgumbel:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s]
    z:neg .dist._standardize[x;l;s];
    $[z=0w;0f;(exp z-exp z)%s]
   };x;loc;scale;0b]
 };
.dist.pgumbel:{[x;loc;scale]
  .dist._eval_cont[{[x;l;s] exp neg exp neg .dist._standardize[x;l;s]};x;loc;scale;0b]
 };
.dist.qgumbel:{[p;loc;scale]
  .dist._quant_cont[{[p;l;s] l-s*log neg log p};p;loc;scale;0b]
 };
.dist.rgumbel:{[n;loc;scale] .dist.qgumbel[.dist._uniform n;loc;scale]};

/ Inverse Gaussian with mean mu and shape lam.
.dist.dinvgauss:{[x;mu;lam]
  .dist._eval_cont[{[x;m;l]
    if[(x<=0f) or x=0w; :0f];
    a:$[0f=x-m;0f;((sqrt l)%sqrt x)*(x-m)%m];
    exp 0.5*((log l%2f*.special.PI)-3f*log x)-a*a
   };x;mu;lam;1b]
 };

/ Chhikara-Folks: b^2-a^2 = 4 lam/mu. Scale the second normal tail
/ before multiplying so exp(2 lam/mu) never overflows for large shape.
.dist._ig_prob:{[x;m;l;rightTail]
  if[x<=0f; :$[rightTail;1f;0f]];
  if[x=0w; :$[rightTail;0f;1f]];
  w:(sqrt l)%sqrt x;
  a:$[0f=x-m;0f;w*(x-m)%m];
  / For b=a+2w expand phi(a)*(M(a)-M(b)), where the normal Mills
  / ratio satisfies M'(a)=a*M(a)-1. Subtracting the tails loses digits.
  if[rightTail and w<1e-6;
    if[a>=38.5; :0f];
    q:.dist._pnorm_scalar[neg a;0f;1f];
    d:.dist.dnorm[a;0f;1f]-a*q;
    :2f*w*d-w*q-a*d];
  b:w*1f+x%m;
  y:b%.special._SQRT2;
  corr:$[y<=0.46875;
    (exp 2f*l%m)*.dist._pnorm_scalar[neg b;0f;1f];
    0.5*(exp neg 0.5*a*a)*.special._erfcx_pos y];
  $[rightTail;0f|.dist._pnorm_scalar[neg a;0f;1f]-corr;1f&.dist._pnorm_scalar[a;0f;1f]+corr]
 };

.dist.pinvgauss:{[x;mu;lam]
  .dist._eval_cont[.dist._ig_prob[;;;0b];x;mu;lam;1b]
 };

.dist._ig_quant:{[m;l;p]
  / Solve for log(x) so very small roots retain relative precision.
  rightTail:p>0.5;
  target:$[rightTail;1f-p;p];
  f:{[m;l;rightTail;target;t] .dist._ig_prob[exp t;m;l;rightTail]-target}[m;l;rightTail;target;];
  r:.opt.brent[f;-746f;710f;()!()];
  .dist.validate[r`converged;"inverse Gaussian quantile did not converge"];
  exp r`x
 };
.dist.qinvgauss:{[p;mu;lam]
  .dist._quant_cont[{[p;m;l] .dist._ig_quant[m;l;] each p};p;mu;lam;1b]
 };

.dist.rinvgauss:{[n;mu;lam]
  .dist._params[mu;lam;1b];
  .dist._validate_n n;
  n:`long$n;
  / Michael-Schucany-Haas, rationalized to retain the smaller root.
  z:.dist.rnorm[n;0f;1f];
  / Scale the denominator by lam/mu when mu is larger, so even a
  / ratio beyond the float range leaves a representable smaller root.
  scale:mu|lam;
  h:lam%scale;
  v:(0.5*mu%scale)*z*z;
  small:?[z=0f;`float$mu;(mu&lam)%h+v+sqrt v*(2f*h)+v];
  r:small%mu;
  ?[(n?1f)<1f%1f+r;small;mu%r]
 };

/ Multivariate normal. Each observation is a row.
.dist._mv_params:{[mu;sigma]
  m:.la._check_vec_finite[mu;"mu must be a finite vector"];
  .dist.validate[count[m]=count sigma;"mu and sigma dimensions must match"];
  (m;.la.chol sigma)
 };

.dist.ldmvnorm:{[x;mu;sigma]
  (m;L):.dist._mv_params[mu;sigma];
  single:.la._is_num_vec x;
  X:.la._check_rect_finite[$[single;enlist x;x];"x must be a vector or matrix"];
  .dist.validate[count[m]=count first X;"x and mu dimensions must match"];
  Z:flip .la.solve_tri_lower[L;flip X-\:m];
  base:(count[m]*log 2f*.special.PI)+.la.logdet sigma;
  lp:(-0.5*base)-sum each (0.5*Z)*Z;
  $[single;first lp;lp]
 };
.dist.dmvnorm:{[x;mu;sigma] exp .dist.ldmvnorm[x;mu;sigma]};

.dist.rmvnorm:{[n;mu;sigma]
  .dist._validate_n n;
  (m;L):.dist._mv_params[mu;sigma];
  if[n=0; :()];
  d:count m;
  Z:(`long$n;d)#.dist.rnorm[(`long$n)*d;0f;1f];
  (Z mmu flip L)+\:m
 };

/ Discrete distributions use the leftmost support point at a CDF jump.
.dist._disc_eval:{[fn;k;mass]
  .special._unary_num[{[fn;mass;x]
    if[null x; :0n];
    if[(-7h=type x) and 0W<>abs x; :fn x];
    x:.special._to_float x;
    if[0w=abs x; :$[mass or x<0f;0f;1f]];
    i:$[abs[x]>=4503599627370496f;x;floor x];
    if[mass and 0f<>x-i; :0f];
    fn $[0f>x-i;i-1;i]
   }[fn;mass;];k;"k must be numeric"]
 };

.dist._quantiles:{[fn;u;discrete]
  .dist.validate[.dist._is_num_arg u;"probability must be numeric"];
  if[0=count u; :$[discrete;`long$();`float$()]];
  u:`float$u;
  .dist.validate[all $[discrete;(u>=0f) and (1f-u)>=0f;(u>0f) and (1f-u)>0f];"invalid probability"];
  fn each u
 };

.dist._success:{[p]
  .dist.validate[.dist._is_pos_finite p;"p must be positive and finite"];
  .dist.validate[0f<=1f-p;"p must be at most one"];
  `float$p
 };

.dist._geom_mass:{[p;k]
  $[k<1;0f;k=1;p;0f=1f-p;0f;p*exp (k-1)*.special._log1p_one neg p]
 };
.dist._geom_cdf:{[p;k]
  $[k<1;0f;0f=1f-p;1f;neg .special._expm1_one k*.special._log1p_one neg p]
 };
.dist._geom_quant:{[p;u]
  if[(0f=u) or 0f=1f-p; :1];
  if[0f=1f-u; :0W];
  t:.special._log1p_one[neg u]%.special._log1p_one neg p;
  if[t>=9223372036854775808f; :0W];
  k:1|floor t;
  if[0f<=.dist._geom_cdf[p;k-1]-u; :k-1];
  k+`long$0f>.dist._geom_cdf[p;k]-u
 };
.dist.dgeom:{[k;p] .dist._disc_eval[.dist._geom_mass[.dist._success p;];k;1b]};
.dist.pgeom:{[k;p] .dist._disc_eval[.dist._geom_cdf[.dist._success p;];k;0b]};
.dist.qgeom:{[u;p] .dist._quantiles[.dist._geom_quant[.dist._success p;];u;1b]};
.dist.rgeom:{[num;p] .dist.qgeom[.dist._uniform num;p]};

.dist._disc_quant:{[tail;lo;hi;u]
  if[0f=u; :lo];
  if[0f=1f-u; :hi];
  isSF:u>0.5;
  target:$[isSF;u-1f;u];
  if[hi=0W;
    hi:1;
    while[0f>tail[hi;isSF]-target;
      if[hi=9223372036854775806; :0W];
      hi:$[hi>=4611686018427387904;9223372036854775806;2*hi]]];
  while[lo<hi;
    mid:lo+(hi-lo) div 2;
    $[0f>tail[mid;isSF]-target;lo:mid+1;hi:mid]];
  lo
 };

/ Positive half of the 32-point Gauss-Legendre rule on [-1,1].
.dist._glx:0.048307665687738324 0.14447196158279652 0.23928736225213706 0.33186860228212767 0.42135127613063533 0.50689990893222936 0.5877157572407623 0.66304426693021523 0.73218211874028971 0.79448379596794239 0.84936761373256997 0.89632115576605209 0.93490607593773967 0.96476225558750639 0.98561151154526827 0.99726386184948157;
.dist._glw:0.096540088514727854 0.095638720079274847 0.093844399080804483 0.091173878695763919 0.087652093004403894 0.08331192422694686 0.078193895787070269 0.072345794108848435 0.065822222776361697 0.058684093478535621 0.050998059262376265 0.042835898022226898 0.034273862913021563 0.02539206530926193 0.016274394730906284 0.0070186100094691405;
.dist._gl32:{[lo;hi]
  d:0.5*hi-lo;
  ((lo+d)+d*(neg .dist._glx),.dist._glx;d*.dist._glw,.dist._glw)
 };

/ Subtract the linear term before rounding when the density is concentrated.
.dist._log1pmx:{[u]
  $[0.001>abs u;u*u*-0.5+u*((1f%3f)+u*(-0.25+u*(0.2-u%6f)));.special._log1p[u]-u]
 };

/ For two large shapes the incomplete beta fraction runs out of iterations.
/ Integrate the same beta density in standard deviations about a/(a+b).
.dist._large_beta:{[a;b;p;isSF]
  total:a+b;
  x:a%total; y:b%total;
  z:$[p<0.5;(p-x)%sqrt x*y%total;(y-1f-p)%sqrt x*y%total];
  fromRight:z>0f;
  area:0f;
  / Follow the tail from z, stopping at the beta support. With both shapes
  / above 1024 even the slower gamma limit underflows beyond 60 deviations.
  edge:$[fromRight;sqrt b%x;sqrt a%y];
  if[(60f&edge)>abs z;
    (t;w):.dist._panels[abs z;edge&14f+abs z;4f];
    if[not fromRight;t:neg t];
    u:t*sqrt y%a; v:neg t*sqrt x%b;
    adj:(.dist._stirlerr total)-(.dist._stirlerr a)+.dist._stirlerr b;
    lp:adj+(a*.dist._log1pmx each u)+b*.dist._log1pmx each v;
    area:(sum w*(exp lp)%(1f+u)*1f+v)%sqrt 2f*.special.PI];
  $[isSF=fromRight;area;1f-area]
 };

.dist._nb_params:{[n;p]
  .dist.validate[.dist._is_pos_finite n;"n must be positive and finite"];
  (`float$n;.dist._success p)
 };
.dist._nb_mass:{[n;p;k]
  if[k<0; :0f];
  if[0f=1f-p; :$[k=0;1f;0f]];
  if[k=0; :exp n*log p];
  k:`float$k;
  if[64f<n&k;
    total:n+k;
    se:(.dist._stirlerr total)-(.dist._stirlerr n)+.dist._stirlerr k;
    dv:.dist._bd0_comp[n;total;p]+.dist._bd0_comp[k;total;1f-p];
    :exp (se-dv)+0.5*log (n%total)%2f*.special.PI*k];
  lp:(.special._lnbeta_inv[n;k]-log k)+(n*log p)+k*.special._log1p_one neg p;
  exp lp
 };

/ When b is huge the reflected continued fraction subtracts nearly equal
/ numbers. Integrate the upper tail in s=b*x, where its width stays finite.
.dist._beta_skew:{[a;b;x;isSF]
  start:b*x;
  if[start<=a+1f;
    c:.special._betainc_side[x;1f-x;a;b];
    :$[isSF;1f-c;c]];
  if[start>3500f; :$[isSF;0f;1f]];
  (s;w):.dist._panels[start;start+48f+12f*sqrt a;4f+sqrt a];
  norm:((.special._lgamma_diff[b;a]-a*log b)-.special.lgamma a);
  lp:norm+((a-1f)*log s)+(b-1f)*.special._log1p each neg s%b;
  sf:sum w*exp lp;
  $[isSF;sf;1f-sf]
 };

/ Return -SF for upper-tail comparisons so both branches increase with k.
.dist._nb_tail:{[n;p;k;isSF]
  if[k<0; :$[isSF;-1f;0f]];
  if[0f=1f-p; :$[isSF;0f;1f]];
  b:1f+k;
  if[1f=n; :$[isSF;neg exp b*.special._log1p_one neg p;.dist._geom_cdf[p;b]]];
  / A fair trial gives an exact dyadic CDF while the counts fit in 53 bits.
  if[0f=p-0.5;
    if[0f=n-b; :$[isSF;-0.5;0.5]];
    if[(53>=n+k) and 0f=n-floor n;
      trials:`long$n+k;
      row:trials {(0,x)+x,0}/ enlist 1;
      c:(sum (`long$b)#row)%sum row;
      :$[isSF;c-1f;c]]];
  if[1024f<n&b; :$[isSF;-1f;1f]*.dist._large_beta[n;b;p;isSF]];
  if[1e6<n|b;
    tail:$[n<b;.dist._beta_skew[n;b;p;isSF];.dist._beta_skew[b;n;1f-p;not isSF]];
    :$[isSF;neg tail;tail]];
  $[isSF;neg .special.betainc_xy[1f-p;p;b;n];.special.betainc[p;n;b]]
 };
.dist.dnbinom:{[k;n;p]
  (n;p):.dist._nb_params[n;p];
  .dist._disc_eval[.dist._nb_mass[n;p;];k;1b]
 };
.dist.pnbinom:{[k;n;p]
  (n;p):.dist._nb_params[n;p];
  .dist._disc_eval[.dist._nb_tail[n;p;;0b];k;0b]
 };
.dist.qnbinom:{[u;n;p]
  (n;p):.dist._nb_params[n;p];
  hi:$[0f=1f-p;0;0W];
  .dist._quantiles[.dist._disc_quant[.dist._nb_tail[n;p;;];0;hi;];u;1b]
 };
.dist.rnbinom:{[num;n;p] .dist.qnbinom[.dist._uniform num;n;p]};

.dist._hyper_params:{[M;n;N]
  .dist.validate[all .opt._is_fin_int each (M;n;N);"M, n and N must be finite integers"];
  (M;n;N):`long$(M;n;N);
  .dist.validate[(M>0) and (n within 0,M) and N within 0,M;"M must be positive with n and N in [0,M]"];
  (M;n;N;0|N-M-n;n&N)
 };

.dist._hyper_mass:{[h;k]
  (M;n;N;lo;hi):h;
  if[(k<lo) or k>hi; :0f];
  if[lo=hi; :1f];
  / Conditioning independent binomials on their total avoids subtracting
  / three large log binomial coefficients at a large population size.
  if[10000<M;
    if[N>M div 2; N:M-N; k:n-k];
    p:N%M;
    :(.dist.dbinom[k;n;p]*.dist.dbinom[N-k;M-n;p])%.dist.dbinom[N;M;p]];
  exp .special.lchoose[n;k]+.special.lchoose[M-n;N-k]-.special.lchoose[M;N]
 };

.dist._hyper_tail:{[h;k;isSF]
  (M;n;N;lo;hi):h;
  if[k<lo; :$[isSF;-1f;0f]];
  if[k>=hi; :$[isSF;0f;1f]];
  / Reflection about the midpoint pairs equal masses in a balanced population
  / or half sample. An odd support span puts the midpoint between two jumps.
  if[((n=M-n) or N=M-N) and (1=(hi-lo) mod 2) and (k-lo)=(hi-lo) div 2;
    :$[isSF;-0.5;0.5]];
  fromRight:k>=n*N%M;
  i:`long$k+fromRight;
  term:.dist._hyper_mass[h;i];
  area:term;
  / Sum away from the mode using adjacent mass ratios.
  while[(i<>$[fromRight;hi;lo]) and term>1e-16*area;
    rest:(M-n)-N-i;
    term*:$[fromRight;((n-i)%(i+1))*(N-i)%rest+1;(i%(n-i)+1)*rest%(N-i)+1];
    area+:term;
    i+:$[fromRight;1;-1]];
  $[fromRight;$[isSF;neg area;1f-area];$[isSF;area-1f;area]]
 };
.dist.dhyper:{[k;M;n;N]
  .dist._disc_eval[.dist._hyper_mass[.dist._hyper_params[M;n;N];];k;1b]
 };
.dist.phyper:{[k;M;n;N]
  .dist._disc_eval[.dist._hyper_tail[.dist._hyper_params[M;n;N];;0b];k;0b]
 };
.dist.qhyper:{[u;M;n;N]
  h:.dist._hyper_params[M;n;N];
  .dist._quantiles[.dist._disc_quant[.dist._hyper_tail[h;;];h 3;h 4;];u;1b]
 };
.dist.rhyper:{[num;M;n;N] .dist.qhyper[.dist._uniform num;M;n;N]};

/ Limiting two-sided Kolmogorov probabilities. At the switch the first
/ omitted term of either series is below 1e-40.
.dist._kolm:{[isSF;x]
  if[null x; :0n];
  x:.special._to_float x;
  if[x<0.04; :$[isSF;1f;0f]];
  if[x<1.18;
    a:.special.PI%x;
    prob:((sqrt 2f*.special.PI)%x)*sum exp (-0.125*a*a)*1 9 25 49 81;
    :$[isSF;1f-prob;prob]];
  tail:2f*sum 1 -1 1 -1 1*exp (-2f*x*x)*1 4 9 16 25;
  $[isSF;tail;1f-tail]
 };
.dist.pkolmogorov:{[x] .special._unary_num[.dist._kolm[0b;];x;"x must be numeric"]};
.dist.skolmogorov:{[x] .special._unary_num[.dist._kolm[1b;];x;"x must be numeric"]};

.dist._tail_root:{[prob;p]
  hi:4f;
  isSF:p>0.5;
  target:$[isSF;1f-p;p];
  f:{[prob;isSF;target;x]
    ans:prob[isSF;x];
    $[isSF;target-ans;ans-target]
   }[prob;isSF;target;];
  while[f[hi]<0f;
    hi*:2f;
    if[0w=hi; :0w]];
  res:.opt.brent[f;0f;hi;()!()];
  .dist.validate[res`converged;"quantile did not converge"];
  res`x
 };
.dist.qkolmogorov:{[p] .dist._quantiles[.dist._tail_root[.dist._kolm;];p;0b]};

/ Studentized range. Condition on the largest of r independent standard
/ normals, then average over the independent chi scale for finite v.
.dist._panels:{[lo;hi;step]
  n:1|ceiling (hi-lo)%step;
  d:(hi-lo)%n;
  (x;w):.dist._gl32[0f;d];
  (raze (lo+d*til n)+\:x;(32*n)#w)
 };

.dist._range_params:{[r;v]
  .dist.validate[.opt._is_fin_int r;"r must be a finite integer"];
  .dist.validate[r>=2;"r must be at least two"];
  .dist.validate[.opt._is_num_atom v;"v must be numeric"];
  v:.special._to_float v;
  .dist.validate[v>0f;"v must be positive"];
  (z;w):.dist._panels[-12f;12f;$[r>1000;1f;r>15;2f;4f]];
  cdf:.dist.pnorm[z;0;1];
  sf:.dist.pnorm[neg z;0;1];
  w*:r*.dist.dnorm[z;0;1]*exp (r-1)*.special._log1p each neg sf;
  idx:where w>0f;
  w:w idx;
  (v;(r-1;z idx;cdf idx;w%sum w))
 };

.dist._range_power:{[y;m]
  / Evaluate log(1-y) before multiplication by a large group count.
  exp m*?[y<1e-4;(neg y)*1f+y*0.5+y*((1f%3f)+0.25*y);log 1f-y]
 };

/ In the lower tail the interval probability peaks sharply at z=t/2.
/ Scale by its log curvature and pair nodes on either side of the peak.
.dist._range_lower:{[h;m;outside]
  if[1f<=outside; :0f];
  scale:1f%sqrt 1f+(2f*m*h*.dist.dnorm[h;0;1])%1f-outside;
  (u;w):.dist._gl32[0f;12f*scale];
  y:1f&.dist.pnorm[u-h;0;1]+.dist.pnorm[neg u+h;0;1];
  density:.dist.dnorm[h+u;0;1]+.dist.dnorm[h-u;0;1];
  (m+1)*sum w*density*.dist._range_power[y;m]
 };

/ Given the maximum z, the other r-1 values independently fall within
/ distance t with probability 1 - Phi(z-t)/Phi(z).
.dist._range_inner:{[grid;isSF;t]
  / Even the union bound over all pairs underflows at t=60.
  if[t>=60f; :$[isSF;0f;1f]];
  (m;z;cdf;w):grid;
  if[isSF and m=1; :.special._erfc_scalar 0.5*t];
  / A distant pair concentrates around opposite endpoints +/- t/2.
  if[isSF and t>12f;
    h:0.5*t;
    (z;w):.dist._panels[h-10f;h+10f;$[m>1000;1f;2f]];
    cdf:.dist.pnorm[z;0;1];
    w*:(m+1)*.dist.dnorm[z;0;1]*.dist._range_power[.dist.pnorm[neg z;0;1];m]];
  if[(not isSF) and m>15;
    outside:2f*.dist.pnorm[neg 0.5*t;0;1];
    if[16f<m*outside; :.dist._range_lower[0.5*t;m;outside]]];
  y:1f&(0.5*.special._erfc_scalar each (t-z)%.special._SQRT2)%cdf;
  a:.dist._range_power[y;m];
  if[not isSF; :sum w*a];
  / Keep the leading terms when 1-(1-y)^m would lose the entire tail.
  small:(m*y)*1f-((m-1)*y)*0.5-((m-2)*y)%6f;
  sum w*?[(m*y)<1e-4;small;1f-a]
 };

/ The chi density at sqrt(v) tends to 1/sqrt(pi). Stirling's correction
/ keeps the normalising constant accurate without differencing large logs.
.dist._chi_peak:{[v]
  if[v>128f; :(exp neg .dist._stirlerr 0.5*v)%sqrt .special.PI];
  a:0.5*v;
  exp ((1f-a)*log 2f)+((a-0.5)*log v)-a+.special.lgamma a
 };

/ On the first panel, s=b*u^(8/v) removes the singularity at zero.
/ As v shrinks the mass concentrates near u=1, so halve the last panel.
.dist._chi_origin:{[b;v;root]
  n:1|2+ceiling neg (log v)%log 2f;
  cuts:(1f-0.5 xexp til n),1f;
  panels:.dist._gl32'[-1 _ cuts;1 _ cuts];
  u:raze panels[;0];
  a:8f%v;
  w:(raze panels[;1])*b*a*((b%root) xexp v-1f)*u xexp 7f;
  (b*u xexp a;w)
 };

.dist._range_mix:{[v;grid;q;isSF]
  root:sqrt v;
  step:5f&6f*root%q;
  / If the conditional SF underflows inside the chi grid, integrate the
  / SF even for a CDF request.
  fromRight:isSF or q>60f*root%root+10f;
  if[v<=100f;
    hi:(root+10f)&60f*root%q;
    (s;w):.dist._panels[0f;hi;step];
    w*:(s%root) xexp v-1f;
    if[(v<8f) and not .opt._is_fin_int v;
      (s0;w0):.dist._chi_origin[hi%count[s] div 32;v;root];
      s:s0,32 _ s;
      w:w0,32 _ w];
    w*:exp 0.5*v-s*s;
    t:q*s%root];
  if[v>100f;
    hi:10f&root*(-1f)+60f%q;
    / The pair tail exp(-t^2/4) shifts the chi peak toward zero.
    shift:root*((1f%sqrt 1f+0.5*(q%root) xexp 2)-1f);
    lo:(neg root)|shift-10f;
    if[hi<=lo; :$[isSF;0f;1f]];
    (d;w):.dist._panels[lo;hi;step];
    u:d%root;
    w*:exp ((v-1f)*.dist._log1pmx each u)-u+0.5*d*d;
    t:q*1f+u];
  prob:.dist._chi_peak[v]*sum w*.dist._range_inner[grid;fromRight;] each t;
  prob:0f|1f&prob;
  $[isSF=fromRight;prob;1f-prob]
 };

.dist._range_prob:{[params;isSF;q]
  if[null q; :0n];
  q:.special._to_float q;
  if[q<=0f; :$[isSF;1f;0f]];
  if[q=0w; :$[isSF;0f;1f]];
  (v;grid):params;
  $[v=0w;0f|1f&.dist._range_inner[grid;isSF;q];.dist._range_mix[v;grid;q;isSF]]
 };
.dist.ptukey:{[q;r;v]
  .special._unary_num[.dist._range_prob[.dist._range_params[r;v];0b;];q;"q must be numeric"]
 };
.dist.psturng:{[q;r;v]
  .special._unary_num[.dist._range_prob[.dist._range_params[r;v];1b;];q;"q must be numeric"]
 };
.dist.qsturng:{[p;r;v]
  prob:.dist._range_prob[.dist._range_params[r;v];;];
  .dist._quantiles[.dist._tail_root[prob;];p;0b]
 };

/ Noncentral chi-squared, t and F. Ratios on either side of the mode
/ avoid both exp(-lambda) underflow and subtracting large log factorials.
.dist._nc_ratios:{[mults;mid]
  left:reverse prds 1f%reverse mid#mults;
  left,1f,prds mid _ mults
 };

.dist._nc_weights:{[lam;odd;right]
  if[0f=lam; :(enlist 0f;enlist 1f)];
  k:floor lam;
  / Keep the far left wing for small CDFs dominated by terms well below k.
  left:k&ceiling 39f*sqrt lam;
  j:(k-left)+til 1+left+right;
  w:.dist._nc_ratios[lam%(1 _ j)+$[odd;0.5;0f];left];
  (`float$j;w%sum w)
 };

/ P(a,x)-P(a+1,x) or I_x(a,b)-I_x(a+1,b). Start at the largest
/ difference, which can be far from the Poisson mode in the tails.
.dist._nc_step:{[a;b;x;y]
  if[b=0f;
    if[a>64f;
      dv:.dist._bd0_comp[a;x;1f];
      :(exp neg dv+.dist._stirlerr a)%sqrt 2f*.special.PI*a];
    :exp ((a*log x)-x)-.special._lgamma1p a];
  if[64f<a&b;
    total:a+b;
    se:(.dist._stirlerr total)-(.dist._stirlerr a)+.dist._stirlerr b;
    dv:.dist._bd0_comp[a;total;x]+.dist._bd0_comp[b;total;y];
    :(exp se-dv)*sqrt (b%total)%2f*.special.PI*a];
  lp:(a*.special._log1m[y;x])+b*.special._log1m[x;y];
  exp (lp+.special._lnbeta_inv[a;b])-log a
 };

.dist._nc_base:{[a;b;x;y;isSF]
  / Near the mode the gamma series loses precision in its log prefactor.
  if[(b=0f) and a>=8e4; :(.special._gammainc_temme_pq[a;x]) isSF];
  if[b=0f; :(.special._gammainc_pq[a;x]) isSF];
  if[1024f<a&b;
    :$[y<x;.dist._large_beta[b;a;y;not isSF];.dist._large_beta[a;b;x;isSF]]];
  $[isSF;.special.betainc_xy[y;x;b;a];.special.betainc_xy[x;y;a;b]]
 };

.dist._nc_sum:{[weights;a;b;xy;isSF]
  (j;w):weights;
  shapes:a+j;
  / Below the normal float range I_y(b,a) reduces to y^b / (b B(b,a)).
  if[1=count xy;
    upperTail:sum w*exp (b*first xy)+(.special._lnbeta_inv[;b] each shapes)-log b;
    :$[isSF;upperTail;1f-upperTail]];
  (x;y):xy;
  edge:$[isSF;first shapes;last shapes];
  base:.dist._nc_base[edge;b;x;y;isSF];
  if[1=count j; :base];
  t:-2 _ shapes;
  mults:$[b=0f;x%1f+t;x*(t+b)%1f+t];
  mid:sum mults>1f;
  step:.dist._nc_step[shapes mid;b;x;y]*.dist._nc_ratios[mults;mid];
  / Add positive increments from the small end of the requested tail.
  probs:$[isSF;sums base,step;reverse sums base,reverse step];
  1f&sum w*probs
 };

.dist._nc_mix:{[lam;odd;a;b;xy;isSF]
  right:ceiling 60f+16f*sqrt lam;
  weights:.dist._nc_weights[lam;odd;right];
  prob:.dist._nc_sum[weights;a;b;xy;isSF];
  / CDF terms decrease with j. For either survival series, bound the
  / omitted mass by a geometric sum using the next even weight ratio.
  if[not isSF; :prob];
  (j;w):weights;
  while[((last w)*lam%((1f+last j)-lam))>1e-14*prob;
    right*:2;
    (j;w):.dist._nc_weights[lam;odd;right];
    prob:.dist._nc_sum[(j;w);a;b;xy;isSF]];
  prob
 };

/ Retain log(y) alone when the complementary argument risks underflow.
.dist._nc_beta_args:{[v;num;den]
  lr:(log v)+(log num)-log den;
  if[lr>700f; :enlist neg lr];
  r:v*num%den;
  if[(r=0w) or r=0f; r:exp lr];
  y:1f%1f+r;
  ($[r<1f;r*y;1f-y];y)
 };

/ For x and nc of opposite sign the two t series nearly cancel.
/ Integrate Phi(-nc-x*s/sqrt(df)) against the chi density instead.
.dist._nct_opposite:{[df;x;nc]
  if[nc>=39f; :0f];
  root:sqrt df;
  scale:root%x;
  hi:(root+12f)&40f*scale;
  step:3f&3f*scale;
  if[df<=100f;
    (s;w):.dist._panels[0f;hi;step];
    w*:(s%root) xexp df-1f;
    if[(df<8f) and not .opt._is_fin_int df;
      (s0;w0):.dist._chi_origin[hi%count[s] div 32;df;root];
      s:s0,32 _ s;
      w:w0,32 _ w];
    w*:exp 0.5*df-s*s;
    z:s%scale];
  if[df>100f;
    lo:(neg root)|-40f;
    hi:12f&(40f*scale)-root;
    if[hi<=lo; :0f];
    (d;w):.dist._panels[lo;hi;step];
    u:d%root;
    w*:exp ((df-1f)*.dist._log1pmx each u)-u+0.5*d*d;
    z:x*1f+u];
  .dist._chi_peak[df]*sum w*.dist.pnorm[neg nc+z;0;1]
 };

.dist._nct_tail:{[df;nc;isSF;x]
  if[x=0f; :.dist.pnorm[$[isSF;nc;neg nc];0;1]];
  if[x<0f; :.dist._nct_tail[df;neg nc;not isSF;neg x]];
  if[nc<0f;
    upperTail:.dist._nct_opposite[df;x;neg nc];
    :$[isSF;upperTail;1f-upperTail]];
  xy:.dist._nc_beta_args[x;x;df];
  lam:0.5*nc*nc;
  even:.dist._nc_mix[lam;0b;0.5;0.5*df;xy;isSF];
  if[nc=0f; :$[isSF;0.5*even;0.5+0.5*even]];
  / AS 243 odd weights sum to erf(nc/sqrt(2)).
  odd:.dist._nc_mix[lam;1b;1f;0.5*df;xy;isSF];
  mass:.special._erf_scalar nc%.special._SQRT2;
  offset:$[isSF;0f;.dist.pnorm[neg nc;0;1]];
  1f&offset+0.5*even+mass*odd
 };

.dist._nc_prob:{[family;df;nc;isSF;x]
  if[null x; :0n];
  x:.special._to_float x;
  if[0w=abs x; :$[isSF=x<0f;1f;0f]];
  if[family=`nct; :.dist._nct_tail[df;nc;isSF;x]];
  if[x<=0f; :$[isSF;1f;0f]];
  if[family=`ncx2; :.dist._nc_mix[0.5*nc;0b;0.5*df;0f;(0.5*x;0f);isSF]];
  xy:.dist._nc_beta_args[x;df 0;df 1];
  .dist._nc_mix[0.5*nc;0b;0.5*df 0;0.5*df 1;xy;isSF]
 };

.dist._nc_df:{[df]
  .dist.validate[.dist._is_pos_finite df;"degrees of freedom must be positive and finite"];
  `float$df
 };

.dist._nc_param:{[family;nc]
  .dist.validate[.dist._is_finite_scalar nc;"nc must be finite"];
  .dist.validate[(family=`nct) or nc>=0f;"nc must be nonnegative"];
  `float$nc
 };

.dist._nc_cdf:{[family;df;nc;x]
  prob:.dist._nc_prob[family;df;.dist._nc_param[family;nc];0b;];
  .special._unary_num[prob;x;"x must be numeric"]
 };

/ Both inversions solve against the smaller tail to preserve 1-p.
.dist._nc_root:{[family;df;fixed;quant;p]
  / The rounded public CDF can differ from one minus the survival tail.
  bounded:(not quant) and family<>`nct;
  if[bounded; if[.opt._le[.dist._nc_prob[family;df;0f;0b;fixed];p]; :0f]];
  isSF:p>0.5;
  target:$[isSF;1f-p;p];
  prob:$[quant;.dist._nc_prob[family;df;fixed;isSF;];.dist._nc_prob[family;df;;isSF;fixed]];
  f:{[prob;isSF;target;v]
    tail:prob v;
    $[isSF;target-tail;tail-target]
   }[prob;isSF;target;];
  opts:`increasing`xtol!(quant;1e-14);
  if[bounded; opts[`low]:0f];
  if[not quant; :.opt.brentq_expanding[f;opts]];
  / A log coordinate gives relative resolution near zero. The signed
  / log1p coordinate also spans both tails of the t distribution.
  scale:$[family=`nct;{(signum x)*.special._expm1_one abs x};{exp x}];
  root:.opt.brentq_expanding[{[f;scale;v] f scale v}[f;scale;];opts];
  result:scale root;
  .dist.validate[1e-9>=abs (f result)%target;"quantile probability residual too large"];
  result
 };

.dist._nc_quant:{[family;df;nc;p]
  nc:.dist._nc_param[family;nc];
  .dist._quantiles[.dist._nc_root[family;df;nc;1b;];p;0b]
 };

.dist._nc_inverse:{[family;df;x;p]
  .dist.validate[.dist._is_finite_scalar x;"x must be finite"];
  .dist.validate[.dist._is_finite_scalar p;"p must be finite"];
  .dist.validate[(p>0f) and (1f-p)>0f;"p must be in (0,1)"];
  .dist._nc_root[family;df;`float$x;0b;`float$p]
 };

.dist.pncx2:{[x;df;nc] .dist._nc_cdf[`ncx2;.dist._nc_df df;nc;x]};
.dist.qncx2:{[p;df;nc] .dist._nc_quant[`ncx2;.dist._nc_df df;nc;p]};
.dist.ncx2_nc:{[x;df;p] .dist._nc_inverse[`ncx2;.dist._nc_df df;x;p]};
.dist.pnct:{[x;df;nc] .dist._nc_cdf[`nct;.dist._nc_df df;nc;x]};
.dist.qnct:{[p;df;nc] .dist._nc_quant[`nct;.dist._nc_df df;nc;p]};
.dist.nct_nc:{[x;df;p] .dist._nc_inverse[`nct;.dist._nc_df df;x;p]};
.dist.pncf:{[x;df1;df2;nc] .dist._nc_cdf[`ncf;(.dist._nc_df df1;.dist._nc_df df2);nc;x]};
.dist.qncf:{[p;df1;df2;nc] .dist._nc_quant[`ncf;(.dist._nc_df df1;.dist._nc_df df2);nc;p]};
.dist.ncf_nc:{[x;df1;df2;p] .dist._nc_inverse[`ncf;(.dist._nc_df df1;.dist._nc_df df2);x;p]};
