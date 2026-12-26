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
.dist._is_num_arg:{[v]
  t:type v;
  $[(0>t) and (abs t) within 5 9h; 1b;
    t in 5 6 7 8 9h; 1b;
    0h=t; $[0=count v; 1b; all (type each v) in -5 -6 -7 -8 -9h];
    0b]
 };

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

/ @desc Scalar normal CDF via W. J. Cody (1969) rational Chebyshev erfc
/ @param x:float — scalar input value
/ @param mu:float — mean
/ @param sigma:float — standard deviation (> 0)
/ @return float — CDF value
.dist._pnorm_scalar:{[x;mu;sigma]
  if[null x; :0n];
  tx:type x;
  if[(-7h=tx) and 0W=abs x; :$[x>0;1f;0f]];
  if[(-6h=tx) and 0Wi=abs x; :$[x>0i;1f;0f]];
  if[(-5h=tx) and 0Wh=abs x; :$[x>0h;1f;0f]];
  if[x=0w; :1f];
  if[x=-0w; :0f];
  tm:type mu;
  sf:"f"$sigma;
  z:$[(tx in -5 -6 -7h) and (tm in -5 -6 -7h) and ((x>=0)=(mu>=0));
    ("f"$((`long$x)-`long$mu))%sf;
    [xf:"f"$x; mf:"f"$mu; d:xf-mf; $[0w=abs d; (xf%sf)-mf%sf; d%sf]]];
  if[z=0w; :1f];
  if[z=-0w; :0f];
  az:abs z;
  y:az%1.4142135623730951;
  if[y<=0.46875;
    ysq:y*y;
    num:3.20937758913846947e3+ysq*3.77485237685302021e2+ysq*1.13864154151050156e2+ysq*3.16112374387056560e0+ysq*1.85777706184603153e-1;
    den:2.84423683343917062e3+ysq*1.28261652607737228e3+ysq*2.44024637934444173e2+ysq*2.36012909523441209e1+ysq;
    e:y*num%den;
    :$[z<0f; 0.5-0.5*e; 0.5+0.5*e]];
  / At |z| >= 38.5, 0.5*erfc(|z|/sqrt 2) underflows below binary64 min subnormal (2^-1075).
  / Splitting az at 1/16 ensures z16^2 is exact in binary64, avoiding tail-exponent cancellation.
  if[az>=38.5; :$[z<0f; 0f; 1f]];
  z16:(floor 16f*az)%16f;
  ex:(exp neg 0.5*z16*z16)*exp neg 0.5*(az-z16)*az+z16;
  erfc_y:$[y<=4f;
    [num:1.23033935479799725e3+y*2.05107837782607147e3+y*1.71204761263407058e3+y*8.81952221241769090e2+y*2.98635138197400131e2+y*6.61191906371416295e1+y*8.88314979438837594e0+y*5.64188496988670089e-1+y*2.15311535474403846e-8;
     den:1.23033935480374942e3+y*3.43936767414372164e3+y*4.36261909014324716e3+y*3.29079923573345963e3+y*1.62138957456669019e3+y*5.37181101862009858e2+y*1.17693950891312499e2+y*1.57449261107098347e1+y;
     ex*num%den];
    [u:1f%y*y;
     num:6.58749161529837803e-4+u*1.60837851487422766e-2+u*1.25781726111229246e-1+u*3.60344899949804439e-1+u*3.05326634961232344e-1+u*1.63153871373020978e-2;
     den:2.33520497626869185e-3+u*6.05183413124413191e-2+u*5.27905102951428412e-1+u*1.87295284992346047e0+u*2.56852019228982242e0+u;
     (ex%y)*(0.564189583547756287-u*num%den)]];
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

/ @desc Normal quantile function via Acklam's algorithm (scalar)
/ @param p:float — probability (0 < p < 1)
/ @param mu:float — mean
/ @param sigma:float — standard deviation (> 0)
/ @return float — quantile value
.dist.qnorm_scalar:{[p;mu;sigma]
  .dist.validate[(p>0f) and (1f-p)>0f;"p must be in (0,1)"];
  .dist.validate[sigma>0f;"sigma must be positive"];
  / Acklam coefficients
  a1:-3.969683028665376e+01;
  a2:2.209460984245205e+02;
  a3:-2.759285104469687e+02;
  a4:1.383577518672690e+02;
  a5:-3.066479806614716e+01;
  a6:2.506628277459239e+00;
  /
  b1:-5.447609879822406e+01;
  b2:1.615858368580409e+02;
  b3:-1.556989798598866e+02;
  b4:6.680131188771972e+01;
  b5:-1.328068155288572e+01;
  /
  c1:-7.784894002430293e-03;
  c2:-3.223964580411365e-01;
  c3:-2.400758277161838e+00;
  c4:-2.549732539343734e+00;
  c5:4.374664141464968e+00;
  c6:2.938163982698783e+00;
  /
  d1:7.784695709041462e-03;
  d2:3.224671290700398e-01;
  d3:2.445134137142996e+00;
  d4:3.754408661907416e+00;
  /
  plo:0.02425;
  phi:1-plo;
  /
  / For scalar p: use conditional logic
  / Central region
  $[(p>=plo) & p<=phi;
    [qq:p-0.5; rr:qq*qq;
     numer:(a1*rr)+a2; numer:(numer*rr)+a3; numer:(numer*rr)+a4; numer:(numer*rr)+a5; numer:(numer*rr)+a6; numer:numer*qq;
     denom:(b1*rr)+b2; denom:(denom*rr)+b3; denom:(denom*rr)+b4; denom:(denom*rr)+b5; denom:(denom*rr)+1;
     mu+(sigma*numer)%denom];
    p<plo;
    [rr:sqrt neg 2*log p;
     numer:(c1*rr)+c2; numer:(numer*rr)+c3; numer:(numer*rr)+c4; numer:(numer*rr)+c5; numer:(numer*rr)+c6;
     denom:(d1*rr)+d2; denom:(denom*rr)+d3; denom:(denom*rr)+d4; denom:(denom*rr)+1;
     mu+(sigma*numer)%denom];
    / p > phi (upper tail)
    [rr:sqrt neg 2*log[1-p];
     numer:(c1*rr)+c2; numer:(numer*rr)+c3; numer:(numer*rr)+c4; numer:(numer*rr)+c5; numer:(numer*rr)+c6;
     denom:(d1*rr)+d2; denom:(denom*rr)+d3; denom:(denom*rr)+d4; denom:(denom*rr)+1;
     mu+(sigma*neg numer)%denom]
  ]
 };
/ @desc Normal quantile function via Acklam's algorithm
/ @param pp:float — probability (0 < p < 1) - scalar or vector
/ @param mu:float — mean
/ @param sigma:float — standard deviation
/ @return float — quantile value(s)
.dist.qnorm:{[pp;mu;sigma]
  .dist.qnorm_scalar[;mu;sigma] each pp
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
  z:df%(df+xx*xx);
  a:df%2f;
  b:0.5;
  betacdf:0.5*.special.betainc[;a;b] each z;
  ?[xx<0;betacdf;1f-betacdf]
 };

/ @desc Student's t quantile function via Halley's method
/ @param pp:float — probability (0 < p < 1)
/ @param df:float — degrees of freedom (> 0)
/ @return float — quantile value(s)
.dist.qt_scalar:{[p;df]
  .dist.validate[(p>0f)&p<1f;"p must be in (0,1)"];
  .dist.validate[df>0f;"df must be positive"];
  / Cornish-Fisher initial guess for df >= 5
  z:.dist.qnorm_scalar[p;0f;1f];
  x:$[df>=5f;
    [g2:6f%(df-4f);
     / x_0 = z + (g2/4)*(z^3 - 3*z)
     z+((g2%4f)*((z*z*z)-(3f*z)))];
    / Fallback for df < 5: plain normal quantile
    z];
  / Halley's method iterations
  ii:0; maxiter:20; tol:1e-12;
  while[(ii<maxiter) and (tol<abs fx:.dist.pt[x;df]-p);
    fpx:.dist.dt[x;df];
    / Second derivative of t PDF:
    /   fppx = -dt(x; df) * x * (df+1) / (df + x^2)
    denom_fpp:df+(x*x);
    fppx:$[abs[denom_fpp]>1e-12; (neg fpx)*x*(df+1f)%denom_fpp; 0f];
    / Halley step
    numer:2f*fx*fpx;
    denom:(2f*fpx*fpx)-(fx*fppx);
    delta:$[abs[denom]>1e-200; numer%denom; fx%fpx];
    x:x-delta;
    ii+:1];
  x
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
  z:(df1*xx)%(df1*xx)+df2;
  a:df1%2f;
  b:df2%2f;
  .special.betainc[;a;b] each z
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
