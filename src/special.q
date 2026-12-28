/ special.q — Special Functions for qstats
/ qstats: Statistical Testing & Diagnostics for Q/kdb+
/ License: MIT
/ Namespace: .special

.special.PI:acos -1f;
.special._SQRT2:sqrt 2f;
.special._SQRT_PI_2:0.5*sqrt .special.PI;

/ @desc Log-gamma function via Lanczos approximation (g=7, n=9)
/ @param z:float — input value(s)
/ @return float — ln(Gamma(z))
.special.lgamma:{[z_input]
  / Lanczos coefficients for g=7, n=9
  c0:0.99999999999980993;
  c1:676.5203681218851;
  c2:-1259.1392167224028;
  c3:771.32342877765313;
  c4:-176.61502916214059;
  c5:12.507343278686905;
  c6:-0.13857109526572012;
  c7:9.9843695780195716e-6;
  c8:1.5056327351493116e-7;
  g:7f;
  /
  / Handle reflection for z < 0.5
  / For very small positive z (<0.1), use recurrence first: lgamma(z) = lgamma(z+1) - ln(z)
  use_recurrence:(z_input>0)&z_input<0.1;
  zz_adj:?[use_recurrence;z_input+1;z_input];
  recur_corr:?[use_recurrence;neg log z_input;0f];
  /
  use_reflection:zz_adj<0.5;
  zz:?[use_reflection;1f-zz_adj;zz_adj];
  /
  / Compute Ag(z) = c0 + sum(ck/(z+k-1))
  ag:c0;
  ag+:c1%(zz+0f);
  ag+:c2%(zz+1f);
  ag+:c3%(zz+2f);
  ag+:c4%(zz+3f);
  ag+:c5%(zz+4f);
  ag+:c6%(zz+5f);
  ag+:c7%(zz+6f);
  ag+:c8%(zz+7f);
  /
  / Compute lgamma via Lanczos formula
  term1:0.5*log 2*.special.PI;
  term2:(zz-0.5)*log zz+g-0.5;
  term3:neg zz+g-0.5;
  term4:log ag;
  result:term1+term2+term3+term4;
  /
  / Apply reflection formula for z < 0.5
  / lgamma(z) = ln(pi) - ln(|sin(pi*z)|) - lgamma(1-z)
  / Note: q's `-` is right-associative, so a - b - c parses as a - (b - c).
  / Parenthesise the first subtraction to get the intended (a - b) - c.
  reflection_term:((log .special.PI) - (log abs sin .special.PI*zz_adj)) - result;
  final:?[use_reflection;reflection_term;result];
  / Apply recurrence correction
  final+recur_corr
 };

/ @desc Regularized incomplete beta function I_x(a,b) via Lentz continued fraction.
/ Helper for .special.betainc. Use the dispatcher (.special.betainc) directly
/ unless you have a specific reason; this helper assumes the caller has already
/ applied symmetry so the relevant x is in the smaller half.
/ @param xx:float — upper limit (0 < x < 1)
/ @param yy:float — 1-x, passed separately so a tiny complement is not rounded away
/ @param aa:float — shape parameter a > 0
/ @param bb:float — shape parameter b > 0
/ @return float — I_x(a,b)
.special.betainc_cf:{[xx;yy;aa;bb]
  / Front factor: x^a * (1-x)^b / B(a,b)
  front:exp ((aa*.special._log1m[yy;xx])+(bb*.special._log1m[xx;yy]))+.special._lnbeta_inv[aa;bb];
  / Continued fraction via Lentz's method
  / The CF is: 1/(1+ d1/(1+ d2/(1+ d3/(1+ ...))))
  / where d_{2m} = m*(b-m)*x / ((a+2m-1)*(a+2m))
  /       d_{2m+1} = -(a+m)*(a+b+m)*x / ((a+2m)*(a+2m+1))
  tiny:1e-30;
  ff:1f;
  cc:1f;
  dd:0f;
  ii:1;
  ok:0b;
  while[ii<=200;
    mm:ii div 2;
    dm:$[0=ii mod 2;
      / Even: d_{2m} = m*(b-m)*x / ((a+2m-1)*(a+2m))
      (mm*(bb-mm)*xx) % ((aa+ii-1)*(aa+ii));
      / Odd: d_{2m+1} = -(a+m)*(a+b+m)*x / ((a+2m)*(a+2m+1))
      (neg (aa+mm)*(aa+bb+mm)*xx) % ((aa+ii-1)*(aa+ii))
    ];
    dd:1+dm*dd;
    if[(abs dd)<tiny; dd:tiny];
    dd:1%dd;
    cc:1+dm%cc;
    if[(abs cc)<tiny; cc:tiny];
    delta:cc*dd;
    ff:ff*delta;
    / A lone delta~1 is spurious when the even-step terms are tiny; require two in a row.
    $[1e-12>abs delta-1; [if[ok; ii:201]; ok:1b]; ok:0b];
    ii+:1;
  ];
  front%(aa*ff)
 };

/ @desc Regularized incomplete beta via power series. Numerically stable for
/ small parameters and x in the small half of [0, 1] where the Lentz CF
/ collapses (mixing positive/negative terms with poor cancellation).
/ Identity: I_x(a,b) = (x^a (1-x)^b / (a B(a,b))) * 2F1(a+b, 1; a+1; x)
/ Hypergeometric series: sum_{k=0}^inf (a+b)_k/(a+1)_k * x^k with term
/ recurrence t_k = t_{k-1} * (a+b+k-1)/(a+k) * x.
/ Geometric convergence ratio approaches x, so x <= 0.5 ensures convergence
/ within 50 iters at 1e-15 precision.
.special.betainc_series:{[xx;yy;aa;bb]
  / Front factor: x^a * (1-x)^b / (a * B(a,b)).
  front:exp (((aa*.special._log1m[yy;xx])+(bb*.special._log1m[xx;yy]))+.special._lnbeta_inv[aa;bb])-log[aa];
  s:1f;
  term:1f;
  k:1;
  while[k<200;
    term*:((aa+bb+k-1f)%(aa+k))*xx;
    s+:term;
    if[(abs term)<1e-15*abs s; k:200];
    k+:1;
  ];
  front*s
 };

/ @desc Regularized incomplete beta function I_x(a,b).
/ Dispatcher: applies the (1-x, b, a) symmetry to keep x in the smaller half,
/ then picks the power series (numerically stable for small parameters and
/ small x) or the Lentz CF based on Cephes' standard gate (b*x <= 1 AND
/ x <= 0.5). The earlier impl used CF unconditionally, which lost precision
/ for a, b <= 0.5 -- producing non-monotone outputs visible at a=b=0.1.
/ @param xx:float — upper limit (0 <= x <= 1)
/ @param aa:float — shape parameter a > 0
/ @param bb:float — shape parameter b > 0
/ @return float — I_x(a,b)
.special.betainc:{[xx;aa;bb] .special.betainc_xy[xx;1f-xx;aa;bb]};

/ @desc I_x(a,b) for a caller that knows y=1-x more accurately than 1f-x
/ (x near 1, e.g. df%df+stat with tiny stat), so the complement is not rounded away.
/ @param xx:float — upper limit (0 <= x <= 1)
/ @param yy:float — 1-x
/ @param aa:float — shape parameter a > 0
/ @param bb:float — shape parameter b > 0
/ @return float — I_x(a,b)
.special.betainc_xy:{[xx;yy;aa;bb]
  if[xx<=0f; :0f];
  if[yy<=0f; :1f];
  if[xx>(aa+1)%(aa+bb+2); :1f-.special._betainc_side[yy;xx;bb;aa]];
  / x just below the flip point rounds, and the fraction truncates, for huge a (df ~ 1e9). The
  / series on the exact complement is accurate while it does not cancel (1-J >= 1%).
  if[(yy<=0.5) and (aa*yy)<=64f;
    jj:.special.betainc_series[yy;xx;bb;aa];
    if[jj<=0.99; :1f-jj]];
  .special._betainc_side[xx;yy;aa;bb]
 };

/ Series or continued fraction, no symmetry flip (the caller already chose the side).
/ Note: ((bb*xx)<=1f), not (bb*xx<=1f) — q right-to-left would otherwise
/ parse the latter as `bb * (xx<=1f)`, multiplying by a bool.
.special._betainc_side:{[xx;yy;aa;bb]
  $[((bb*xx)<=1f) and xx<=0.5;
    .special.betainc_series[xx;yy;aa;bb];
    .special.betainc_cf[xx;yy;aa;bb]]
 };

/ log(1-x): from x when x is small (1f-x would round), from the caller's exact complement otherwise.
/ Also gives log(y)=log(1-(1-y)) accurately for y near 1.
.special._log1m:{[xx;yy] $[xx<=0.5; .special._log1p neg xx; log yy]};

/ log(1+u) without the rounding of 1f+u (Kahan).
.special._log1p:{[u] v:1f+u; $[v=1f;u;(u*log v)%v-1f]};

/ lgamma(x+d)-lgamma(x) for d >= 0. Beyond x=10 the Stirling series difference
/ avoids cancelling two ~x*log(x) terms (1e-6 absolute error at x=5e8).
.special._lgamma_diff:{[x;d]
  if[x<10f; :(.special.lgamma x+d)-.special.lgamma x];
  / Stirling remainder 1/12u - 1/360u^3 + 1/1260u^5 - 1/1680u^7 in Horner form.
  corr:{r:1f%x; q:r*r; r*(1f%12f)-q*(1f%360f)-q*(1f%1260f)-q%1680f};
  (((x-0.5)*.special._log1p d%x)+d*(log x+d)-1f)+(corr x+d)-corr x
 };

/ lgamma(a+b)-lgamma(a)-lgamma(b) = -log B(a,b), differencing against the larger argument.
.special._lnbeta_inv:{[aa;bb] (.special._lgamma_diff[aa|bb;aa&bb])-.special.lgamma aa&bb};

/ Scalar finite positive check (short-circuiting to avoid 'type on non-numeric/vector).
.special._is_pos_finite:{[v]
  $[(0>type v) and (abs type v) within 5 9h;
    (not v~0W) and (not v~0Wi) and (not v~0Wh) and (v>0f) and v<0w;
    0b]
 };

/ Log-gamma(a+1) without Lanczos cancellation near a = 0.
.special._lgamma1p:{[a]
  $[(abs a)<1e-4;
    a*(-0.57721566490153286+a*(0.82246703342411322+a*(-0.40068563438653143+a*0.27058080842778455)));
    .special.lgamma[a+1f]]
 };

/ @desc Regularized incomplete gamma P(a,x) - Series expansion helper
/ @param aa:float — shape parameter a > 0
/ @param xx:float — upper limit of integration x >= 0
/ @return float — P(a,x) via series
.special.gammainc_series:{[aa;xx]
  / Series: P(a,x) = exp(-x + a*ln(x) - lgamma(a+1)) * sum(x^n / prod(a+k))
  lnpre:(neg xx)+(aa*log[xx])-.special._lgamma1p[aa];
  sm:1f;
  term:1f;
  nn:1;
  while[nn<5000;
    term:term*xx%(aa+nn);
    sm:sm+term;
    if[(abs term)<1e-15*abs sm; nn:5000];
    nn+:1;
  ];
  (exp lnpre)*sm
 };

/ Small-a series for (P; Q) without 1 - P cancellation when a < 0.05 and x < a + 1.
.special._gammainc_small_a_pq:{[aa;xx]
  u:(aa*log[xx])-.special._lgamma1p[aa];
  s:0f;
  pk:1f;
  k:1;
  while[k<200;
    pk:pk*(neg xx)%k;
    t:pk%(aa+k);
    s:s+t;
    if[(abs t)<1e-15*1f+abs s; k:200];
    k+:1;
  ];
  rest:aa*s;
  eu:exp u;
  expm1u:$[1e-5>abs u; u*(1f+u*(0.5+u*((1f%6f)+u%24f))); eu-1f];
  (0f|1f&eu*(1f+rest); 0f|1f&(neg expm1u)-eu*rest)
 };

/ @desc Regularized incomplete gamma Q(a,x) - Continued fraction helper
/ @param aa:float — shape parameter a > 0
/ @param xx:float — upper limit of integration x >= 0
/ @return float — Q(a,x) = 1-P(a,x) via CF
.special.gammainc_cf:{[aa;xx]
  / Continued fraction for Q(a,x) = 1-P(a,x) using Lentz's method
  / Q(a,x) = exp(-x + a*ln(x) - lgamma(a)) * CF
  lnpre:(neg xx)+(aa*log[xx])-.special.lgamma[aa];
  /
  tiny:1e-30;
  bb_cf:xx+1-aa;
  if[(abs bb_cf)<tiny; bb_cf:tiny];
  cc:1%tiny;
  dd:1%bb_cf;
  ff:dd;
  /
  nn:1;
  while[nn<=5000;
    an:neg nn*(nn-aa);
    bb_cf:bb_cf+2;
    dd:bb_cf+an*dd;
    if[(abs dd)<tiny; dd:tiny];
    cc:bb_cf+an%cc;
    if[(abs cc)<tiny; cc:tiny];
    dd:1%dd;
    delta:dd*cc;
    ff:ff*delta;
    if[1e-15>abs delta-1; nn:5001];
    nn+:1;
  ];
  /
  (exp lnpre)*ff
 };

/ @desc Temme (1979) uniform asymptotic (P; Q) for large shape a >= 1e5.
/ Avoids O(sqrt(a)) series/CF non-convergence and lgamma overflow near x ~ a.
/ @param aa:float — shape parameter a >= 1e5
/ @param xx:float — upper limit of integration x > 0
/ @return float[] — (P(a,x); Q(a,x))
.special._gammainc_temme_pq:{[aa;xx]
  mu:(xx-aa)%aa;
  if[mu<=-1f; :(0f;1f)];
  w:$[1e-3>abs mu;
    mu*mu*0.5+mu*(-1f%3f)+mu*0.25+mu*(-0.2)+mu*(1f%6f)+mu*(-1f%7f)+0.125*mu;
    mu-log 1f+mu];
  eta:(signum mu)*sqrt 2f*0f|w;
  z:eta*sqrt aa;
  c0:$[1e-3>abs eta;
    (1f%3f)+eta*(-1f%12f)+eta*(2f%135f)+eta*-1f%864f;
    (1f%eta)-1f%mu];
  hz:0.5*z*z;
  corr:(exp neg hz)*c0%sqrt 2f*.special.PI*aa;
  erfc_half:0.5*.special._erfc_scalar (abs z)%.special._SQRT2;
  $[z>=0f; [q:0f|1f&erfc_half-corr; (1f-q;q)]; [p:0f|1f&erfc_half+corr; (p;1f-p)]]
 };

/ @desc Regularized incomplete gamma pair (P(a,x); Q(a,x))
/ @param aa:float — shape parameter a > 0 (finite)
/ @param xx:float — upper limit of integration x >= 0
/ @return float[] — (P(a,x); Q(a,x))
.special._gammainc_pq:{[aa;xx]
  if[0>type aa; if[null aa; :(0n;0n)]];
  if[not .special._is_pos_finite aa; '"invalid_arg: shape must be finite and positive"];
  if[0>type xx; if[null xx; :(0n;0n)]];
  if[xx<=0f; :(0f;1f)];
  if[xx=0w; :(1f;0f)];
  if[aa>=1e5; :.special._gammainc_temme_pq[aa;xx]];
  $[xx<aa+1f;
    $[aa<0.05;
      .special._gammainc_small_a_pq[aa;xx];
      [p:.special.gammainc_series[aa;xx]; (p;1f-p)]];
    [q:.special.gammainc_cf[aa;xx]; (1f-q;q)]]
 };

/ @desc Regularized incomplete gamma function P(a,x)
/ @param aa:float — shape parameter a > 0
/ @param xx:float — upper limit of integration x >= 0
/ @return float — P(a,x)
.special.gammainc:{[aa;xx]
  first .special._gammainc_pq[aa;xx]
 };

/ @desc Validate special-function arguments and raise signal on violation
.special.validate:{[check;msg]
  if[not check; '"invalid_arg: ",msg];
 };

/ True iff v is a numeric scalar or 1-D numeric vector (including empty lists).
.special._is_num_arg:{[v]
  t:type v;
  $[(0>t) and (abs t) within 5 9h; 1b; .la._is_num_vec v]
 };

/ Cody (1969) rational Chebyshev erf(y) for 0 <= y <= 0.46875.
.special._erf_small:{[y]
  ysq:y*y;
  num:3.20937758913846947e3+ysq*3.77485237685302021e2+ysq*1.13864154151050156e2+ysq*3.16112374387056560e0+ysq*1.85777706184603153e-1;
  den:2.84423683343917062e3+ysq*1.28261652607737228e3+ysq*2.44024637934444173e2+ysq*2.36012909523441209e1+ysq;
  y*num%den
 };

/ Cody (1969) rational Chebyshev scaled erfcx(y) = exp(y^2)*erfc(y) for y > 0.46875.
.special._erfcx_pos:{[y]
  $[y<=4f;
    [num:1.23033935479799725e3+y*2.05107837782607147e3+y*1.71204761263407058e3+y*8.81952221241769090e2+y*2.98635138197400131e2+y*6.61191906371416295e1+y*8.88314979438837594e0+y*5.64188496988670089e-1+y*2.15311535474403846e-8;
     den:1.23033935480374942e3+y*3.43936767414372164e3+y*4.36261909014324716e3+y*3.29079923573345963e3+y*1.62138957456669019e3+y*5.37181101862009858e2+y*1.17693950891312499e2+y*1.57449261107098347e1+y;
     num%den];
    [u:1f%y*y;
     num:6.58749161529837803e-4+u*1.60837851487422766e-2+u*1.25781726111229246e-1+u*3.60344899949804439e-1+u*3.05326634961232344e-1+u*1.63153871373020978e-2;
     den:2.33520497626869185e-3+u*6.05183413124413191e-2+u*5.27905102951428412e-1+u*1.87295284992346047e0+u*2.56852019228982242e0+u;
     (0.564189583547756287-u*num%den)%y]]
 };

/ Cody (1969) erfc(y) for y > 0.46875 using split-exponent scaling to avoid tail cancellation.
.special._erfc_pos:{[y]
  if[y>=27.3; :0f];
  y16:(floor 16f*y)%16f;
  ex:(exp neg y16*y16)*exp neg (y-y16)*y+y16;
  ex*.special._erfcx_pos y
 };

/ Map integer/float infinities to +-1f (0f if finite).
.special._inf_sign:{[x]
  tx:type x;
  $[(-7h=tx) and 0W=abs x; $[x>0;1f;-1f];
    (-6h=tx) and 0Wi=abs x; $[x>0i;1f;-1f];
    (-5h=tx) and 0Wh=abs x; $[x>0h;1f;-1f];
    x=0w; 1f;
    x=-0w; -1f;
    0f]
 };

.special._erf_scalar:{[x]
  if[null x; :0n];
  isg:.special._inf_sign x;
  if[0f<>isg; :isg];
  xf:"f"$x;
  ax:abs xf;
  e:$[ax<=0.46875; .special._erf_small ax; 1f-.special._erfc_pos ax];
  $[xf<0f; neg e; e]
 };

.special._erfc_scalar:{[x]
  if[null x; :0n];
  isg:.special._inf_sign x;
  if[0f<>isg; :$[isg>0f;0f;2f]];
  xf:"f"$x;
  ax:abs xf;
  $[ax<=0.46875;
    [e:.special._erf_small ax; $[xf<0f; 1f+e; 1f-e]];
    [ec:.special._erfc_pos ax; $[xf<0f; 2f-ec; ec]]]
 };

/ Validate and dispatch a unary special function over scalar, empty, or 1-D vector input.
.special._unary_num:{[fn;v;msg]
  .special.validate[.special._is_num_arg v;msg];
  if[0>type v; :fn v];
  if[0=count v; :`float$()];
  fn each v
 };

/ @desc Error function erf(x) via Cody (1969) rational Chebyshev approximation
/ @param x:float — numeric scalar or 1-D numeric vector
/ @return float|float[] — erf(x)
.special.erf:{[x]
  .special._unary_num[.special._erf_scalar;x;"x must be a numeric scalar or 1-D numeric vector"]
 };

/ @desc Complementary error function erfc(x) = 1 - erf(x) via Cody (1969) approximation
/ @param x:float — numeric scalar or 1-D numeric vector
/ @return float|float[] — erfc(x)
.special.erfc:{[x]
  .special._unary_num[.special._erfc_scalar;x;"x must be a numeric scalar or 1-D numeric vector"]
 };

/ Acklam tail rational approximation from log(p) for 0 < p < 0.02425 (avoids 0.5*y subnormal underflow).
.special._acklam_tail_lp:{[lp]
  rr:sqrt neg 2f*lp;
  num:2.938163982698783e0+rr*4.374664141464968e0+rr*-2.549732539343734e0+rr*-2.400758277161838e0+rr*-3.223964580411365e-1+rr*-7.784894002430293e-3;
  den:1f+rr*3.754408661907416e0+rr*2.445134137142996e0+rr*3.224671290700398e-1+rr*7.784695709041462e-3;
  num%den
 };

/ Acklam rational initial guess for standard normal quantile at 0 < p <= 0.5.
.special._acklam_lo:{[p]
  $[p>=0.02425;
    [qq:p-0.5; rr:qq*qq;
     num:qq*2.506628277459239e0+rr*-3.066479806614716e1+rr*1.383577518672690e2+rr*-2.759285104469687e2+rr*2.209460984245205e2+rr*-3.969683028665376e1;
     den:1f+rr*-1.328068155288572e1+rr*6.680131188771972e1+rr*-1.556989798598866e2+rr*1.615858368580409e2+rr*-5.447609879822406e1;
     num%den];
    .special._acklam_tail_lp log p]
 };

/ Two Halley refinement steps for erf/erfc inversion where err_fn[x] = f(x) / sign(f'(x)).
.special._halley2_erf:{[x;err_fn]
  i:0;
  while[i<2;
    w:(err_fn x)*.special._SQRT_PI_2*exp x*x;
    x-:w%1f+x*w;
    i+:1];
  x
 };

/ Inverse erf(y) for 0 < |y| <= 0.75 via Acklam initial guess + 2 Halley steps.
.special._erfinv_small:{[y]
  p:0.5*1f-abs y;
  x:(neg .special._acklam_lo p)%.special._SQRT2;
  if[y<0f; x:neg x];
  .special._halley2_erf[x;{[y;t] (.special._erf_scalar t)-y}[y;]]
 };

/ Inverse erfc(y) for 0 < y < 1 via Acklam initial guess + Halley/log-erfcx refinement.
.special._erfcinv_pos:{[y]
  if[y<1e-100;
    ly:log y;
    x:(neg .special._acklam_tail_lp ly-0.6931471805599453)%.special._SQRT2;
    i:0;
    while[i<4;
      ex:.special._erfcx_pos x;
      g:((log ex)-x*x)-ly;
      x+:g*ex*.special._SQRT_PI_2;
      i+:1];
    :x];
  x:(neg .special._acklam_lo 0.5*y)%.special._SQRT2;
  .special._halley2_erf[x;{[y;t] y-.special._erfc_scalar t}[y;]]
 };

.special._erfinv_scalar:{[y]
  if[null y; :0n];
  .special.validate[0f=.special._inf_sign y;"y must be in [-1, 1]"];
  yf:"f"$y;
  .special.validate[((1f+yf)>=0f) and (1f-yf)>=0f;"y must be in [-1, 1]"];
  if[0f=1f-yf; :0w];
  if[0f=1f+yf; :-0w];
  if[0f=yf; :0f];
  $[0.75>=abs yf; .special._erfinv_small yf;
    yf>0f; .special._erfcinv_pos 1f-yf;
    neg .special._erfcinv_pos 1f+yf]
 };

.special._erfcinv_scalar:{[y]
  if[null y; :0n];
  .special.validate[0f=.special._inf_sign y;"y must be in [0, 2]"];
  yf:"f"$y;
  .special.validate[(yf>=0f) and (2f-yf)>=0f;"y must be in [0, 2]"];
  if[0f=yf; :0w];
  if[0f=2f-yf; :-0w];
  d:1f-yf;
  if[0f=d; :0f];
  $[0.75>=abs d; .special._erfinv_small d;
    d>0f; .special._erfcinv_pos yf;
    neg .special._erfcinv_pos 2f-yf]
 };

/ @desc Inverse error function erfinv(y) for y in [-1, 1]
/ @param y:float — numeric scalar or 1-D numeric vector in [-1, 1]
/ @return float|float[] — erfinv(y)
.special.erfinv:{[y]
  .special._unary_num[.special._erfinv_scalar;y;"y must be a numeric scalar or 1-D numeric vector"]
 };

/ @desc Inverse complementary error function erfcinv(y) for y in [0, 2]
/ @param y:float — numeric scalar or 1-D numeric vector in [0, 2]
/ @return float|float[] — erfcinv(y)
.special.erfcinv:{[y]
  .special._unary_num[.special._erfcinv_scalar;y;"y must be a numeric scalar or 1-D numeric vector"]
 };

.special._pole_distance:{[x]
  r:x-`long$x;
  .special.validate[(0f<abs r) and (abs r)<=0.5;"polygamma pole"];
  r
 };

/ Bernoulli expansion after shifting away from the poles.
.special._digamma:{[x]
  if[x<0f;
    r:.special._pole_distance x;
    :.special._digamma[1f-x]-.special.PI%tan .special.PI*r];
  .special.validate[x>0f;"digamma pole"];
  s:0f;
  while[x<8f; s-:1f%x; x+:1f];
  u:1f%x*x;
  b:(1f%12f)-u*(1f%120f)-u*(1f%252f)-u*(1f%240f)-u*(1f%132f)-u*691f%32760f;
  (s+log x)-(0.5%x)+u*b
 };

/ Euler-Maclaurin tail for n! times Hurwitz zeta(n+1,x).
.special._poly_pos:{[n;x]
  m:0|ceiling (10f+n)-x;
  t:x+m;
  b:1 -1 1 -1 1 -691f%12 720 30240 1209600 47900160 1307674368000f;
  rising:prds (n+1f+til 11)%t;
  tail:(t%n)+0.5+sum b*rising 0 2 4 6 8 10;
  sign:$[n mod 2;1f;-1f];
  / Past 170! the factorial overflows. Before the tail each successive
  / term is at most exp(-n/(n+10)) times the previous one.
  if[n>170;
    lg:.special.lgamma n+1f;
    :sign*(sum exp lg-(n+1f)*log x+til 48&m)+tail*exp lg-(n+1f)*log t];
  fac:prd 1f+til n;
  sign*fac*(sum (x+til m) xexp neg n+1f)+tail*t xexp neg n+1f
 };

.special._psi:{[n;x]
  if[null x; :0n];
  inf:.special._inf_sign x;
  if[inf=1f; :$[n=0;0w;0f]];
  .special.validate[inf=0f;"x must not be negative infinity"];
  x:`float$x;
  if[n=0; :.special._digamma x];
  if[x>0f; :.special._poly_pos[n;x]];
  / Split at the nearest poles to avoid a shift loop proportional to |x|.
  r:.special._pole_distance x;
  / At half-integers the two infinite series cancel exactly for even n.
  if[(0=n mod 2) and 0f=0.5-abs r; :.special._poly_pos[n;1f-x]];
  d:.special._poly_pos[n;$[r<0f;neg r;1f-r]]-.special._poly_pos[n;1f-x];
  .special._poly_pos[n;$[r<0f;1f+r;r]]+$[n mod 2;d;neg d]
 };

.special.polygamma:{[n;x]
  .special.validate[.opt._is_fin_int n;"order must be an integer"];
  .special.validate[n>=0;"order must be non-negative"];
  .special._unary_num[.special._psi[`long$n;];x;"x must be numeric"]
 };
.special.digamma:{[x] .special.polygamma[0;x]};
.special.trigamma:{[x] .special.polygamma[1;x]};

.special._expit:{[x]
  if[null x; :0n];
  t:exp neg abs `float$x;
  $[x<0f;t;1f]%1f+t
 };
.special.expit:{[x] .special._unary_num[.special._expit;x;"x must be numeric"]};

.special._to_float:{[x]
  inf:.special._inf_sign x;
  $[0f=inf;`float$x;inf*0w]
 };

.special._log1p_one:{[x]
  if[null x; :0n];
  x:.special._to_float x;
  .special.validate[0f<=1f+x;"x must be at least -1"];
  $[1e-4>abs x;x*1f-x*0.5-x*(1f%3f)-x*0.25-x%5f;abs[x]<0.5;.special._log1p x;log 1f+x]
 };
.special.log1p:{[x] .special._unary_num[.special._log1p_one;x;"x must be numeric"]};

.special._expm1_one:{[x]
  if[null x; :0n];
  x:`float$x;
  $[1e-4>abs x;x*1f+x*0.5+x*(1f%6f)+x*(1f%24f)+x%120f;(exp x)-1f]
 };
.special.expm1:{[x] .special._unary_num[.special._expm1_one;x;"x must be numeric"]};

.special._logit:{[p]
  if[null p; :0n];
  p:`float$p;
  .special.validate[(p>=0f) and 0f<=1f-p;"p must be in [0,1]"];
  (log p)-.special._log1p_one neg p
 };
.special.logit:{[p] .special._unary_num[.special._logit;p;"p must be numeric"]};

.special.logsumexp:{[x]
  .special.validate[.special._is_num_arg x;"x must be numeric"];
  if[0=count x; :-0w];
  if[any null x; :0n];
  x:$[.la._has_int_inf x;.special._to_float each x;`float$x];
  a:max x;
  $[0w=abs a;a;a+log sum exp x-a]
 };

.special._lchoose:{[n;k]
  .special.validate[.opt._is_fin_int k;"k must be an integer"];
  .special.validate[(k>=0) and k<=n;"k must be in [0,n]"];
  m:k&n-k;
  $[m=0;0f;.special._lgamma_diff[1f+n-m;m]-.special.lgamma 1f+m]
 };
.special.lchoose:{[n;k]
  .special.validate[.opt._is_fin_int n;"n must be an integer"];
  .special.validate[n>=0;"n must be non-negative"];
  .special._unary_num[.special._lchoose[n;];k;"k must be numeric"]
 };
