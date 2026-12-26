/ optimize.q — Numerical Differentiation, 1D Root-Finding & Minimisation
/ qstats: Statistical Testing & Diagnostics for Q/kdb+
/ License: MIT
/ Namespace: .opt

.opt._EPS:2.220446049250313e-16;
/ Exact IEEE-754 float comparisons (bypassing q's 2^-43 comparison tolerance)
.opt._lt:{[a;b] 0f>a-b};
.opt._le:{[a;b] 0f>=a-b};
.opt._eq:{[a;b] 0f=a-b};

.opt.validate:{[chk;msg]
  if[not chk;'`$"invalid_arg: ",msg];
 };

/ Internal type, finiteness, and options validators
.opt._is_callable:{[fn] ((type fn) within 100 111h) and not fn~(::)};
.opt._is_num_atom:{[v] (0>type v) and (abs type v) within 5 9h};
.opt._is_int_inf:{[v]
  t:type v;
  $[-5h=t;0Wh=abs v;-6h=t;0Wi=abs v;-7h=t;0W=abs v;0b]
 };
.opt._is_fin_scalar:{[v]
  $[.opt._is_num_atom v;(not null v) and (not .opt._is_int_inf v) and 0w>abs `float$v;0b]
 };
.opt._is_fin_int:{[v]
  $[.opt._is_fin_scalar v;[fv:`float$v;(fv=floor fv) and 9e18>abs fv];0b]
 };
.opt._is_num_vec:{[v]
  t:type v;
  $[t in 5 6 7 8 9h;1b;0h=t;all .opt._is_num_atom each v;0b]
 };
.opt._is_fin_vec:{[v]
  $[.opt._is_num_vec v;(0<count v) and all .opt._is_fin_scalar each v;0b]
 };
.opt._is_missing:{[v]
  $[v~(::);1b;.opt._is_num_atom v;null v;0b]
 };
.opt._check_opts:{[opts;allowed]
  .opt.validate[$[99h=type opts;(98h<>type key opts) and 98h<>type value opts;0b];"opts must be a dictionary"];
  ks:key opts;
  if[0<count ks;
    .opt.validate[11h=type ks;"opts keys must be symbols"];
    .opt.validate[all ks in allowed;"unknown option(s)"]];
  opts
 };
.opt._get_opt:{[opts;k;dflt] $[k in key opts;opts k;dflt]};

.opt._eval_scalar:{[fn;xv]
  y:fn xv;
  .opt.validate[.opt._is_fin_scalar y;"function must return a finite numeric scalar"];
  `float$y
 };
.opt._eval_vec:{[fn;xv;mm]
  y:fn xv;
  .opt.validate[.opt._is_fin_vec y;"function must return a finite numeric vector"];
  .opt.validate[mm=count y;"function output length changed during evaluation"];
  `float$y
 };
.opt._try_eval:{[fn;xv]
  y:fn xv;
  $[.opt._is_num_atom y;$[.opt._is_int_inf y;0n;`float$y];0n]
 };

/ Step size matching statsmodels.tools.numdiff._get_epsilon(x, s, epsilon, n)
.opt._get_eps:{[xv;is_sc;s;eps_opt]
  if[.opt._is_missing eps_opt; :(.opt._EPS xexp 1f%s)*0.1|abs xv];
  if[.opt._is_fin_scalar eps_opt;
    ev:`float$eps_opt;
    .opt.validate[ev>0f;"epsilon must be positive"];
    :$[is_sc;ev;(count xv)#ev]];
  .opt.validate[(not is_sc) and .opt._is_fin_vec eps_opt;"epsilon must be a positive finite scalar or vector matching x"];
  ev:`float$eps_opt;
  .opt.validate[(count ev)=count xv;"epsilon length must match x"];
  .opt.validate[all ev>0f;"epsilon must be positive"];
  ev
 };

/ Validate (f; x; opts) for finite-difference routines
.opt._prep_nd:{[fn;x;opts;allowed]
  .opt.validate[.opt._is_callable fn;"f must be callable"];
  .opt._check_opts[opts;allowed];
  is_sc:.opt._is_fin_scalar x;
  .opt.validate[is_sc or .opt._is_fin_vec x;"x must be a finite numeric scalar or non-empty vector"];
  (is_sc;`float$x)
 };

/=============================================================================
/ 1. Numerical differentiation (statsmodels.tools.numdiff parity)
/=============================================================================

/ @desc Finite-difference gradient (scalar f) or Jacobian (vector f)
/ @param f:fn — callable taking float scalar/vector x
/ @param x:float|float[] — evaluation point
/ @param opts:dict — optional keys: epsilon (0n), centered (0b)
/ @return float|float[]|float[][] — derivative, gradient, or m x n Jacobian
.opt.approx_fprime:{[f;x;opts]
  p:.opt._prep_nd[f;x;opts;`epsilon`centered];
  is_sc:p 0; xv:p 1;
  ctr:.opt._get_opt[opts;`centered;0b];
  .opt.validate[-1h=type ctr;"centered must be a boolean"];
  hv:.opt._get_eps[xv;is_sc;$[ctr;3f;2f];.opt._get_opt[opts;`epsilon;0n]];
  if[ctr; hv*:0.5];
  f0:f xv;
  f_sc:.opt._is_fin_scalar f0;
  f_vc:.opt._is_fin_vec f0;
  .opt.validate[f_sc or f_vc;"f(x) must return a finite numeric scalar or non-empty vector"];
  if[is_sc;
    if[f_sc;
      :$[ctr;((.opt._eval_scalar[f;xv+hv])-.opt._eval_scalar[f;xv-hv])%2f*hv;
             ((.opt._eval_scalar[f;xv+hv])-`float$f0)%hv]];
    f0v:`float$f0; mm:count f0v;
    :$[ctr;((.opt._eval_vec[f;xv+hv;mm])-.opt._eval_vec[f;xv-hv;mm])%2f*hv;
           ((.opt._eval_vec[f;xv+hv;mm])-f0v)%hv]];
  nn:count xv;
  if[f_sc;
    f0f:`float$f0;
    res:nn#0f;
    ii:0;
    while[ii<nn;
      xp:xv; xp[ii]+:hv ii;
      res[ii]:$[ctr;[xm:xv; xm[ii]-:hv ii; ((.opt._eval_scalar[f;xp])-.opt._eval_scalar[f;xm])%2f*hv ii];
                    ((.opt._eval_scalar[f;xp])-f0f)%hv ii];
      ii+:1];
    :res];
  f0v:`float$f0; mm:count f0v;
  jcols:();
  ii:0;
  while[ii<nn;
    xp:xv; xp[ii]+:hv ii;
    col:$[ctr;[xm:xv; xm[ii]-:hv ii; ((.opt._eval_vec[f;xp;mm])-.opt._eval_vec[f;xm;mm])%2f*hv ii];
              ((.opt._eval_vec[f;xp;mm])-f0v)%hv ii];
    jcols,:enlist col;
    ii+:1];
  flip jcols
 };

/ @desc Centered finite-difference gradient or Jacobian
/ @param f:fn — callable taking float scalar/vector x
/ @param x:float|float[] — evaluation point
/ @return float|float[]|float[][] — centered gradient or Jacobian
.opt.grad:{[f;x]
  .opt.approx_fprime[f;x;enlist[`centered]!enlist 1b]
 };

/ @desc Forward finite-difference Hessian (statsmodels.tools.numdiff.approx_hess1)
/ @param f:fn — scalar-valued callable
/ @param x:float|float[] — evaluation point
/ @param opts:dict — optional keys: epsilon (0n), return_grad (0b)
/ @return float[][]|dict — n x n Hessian, or `hess`grad dict if return_grad:1b
.opt.approx_hess1:{[f;x;opts]
  p:.opt._prep_nd[f;x;opts;`epsilon`return_grad];
  is_sc:p 0; xv:p 1;
  rg:.opt._get_opt[opts;`return_grad;0b];
  .opt.validate[-1h=type rg;"return_grad must be a boolean"];
  hv:.opt._get_eps[xv;is_sc;3f;.opt._get_opt[opts;`epsilon;0n]];
  f0:.opt._eval_scalar[f;xv];
  if[is_sc;
    g1:.opt._eval_scalar[f;xv+hv];
    f2:.opt._eval_scalar[f;(xv+hv)+hv];
    hm:enlist enlist (((f2-g1)-g1)+f0)%hv*hv;
    :$[rg;`hess`grad!(hm;(g1-f0)%hv);hm]];
  nn:count xv;
  gv:nn#0f;
  ii:0;
  while[ii<nn;
    xp:xv; xp[ii]+:hv ii;
    gv[ii]:.opt._eval_scalar[f;xp];
    ii+:1];
  hm:nn#enlist nn#0f;
  ii:0;
  while[ii<nn;
    jj:ii;
    while[jj<nn;
      xp:xv; xp[ii]+:hv ii; xp[jj]+:hv jj;
      val:(((.opt._eval_scalar[f;xp]-gv ii)-gv jj)+f0)%(hv ii)*hv jj;
      hm[ii;jj]:val; hm[jj;ii]:val;
      jj+:1];
    ii+:1];
  $[rg;`hess`grad!(hm;(gv-f0)%hv);hm]
 };

/ @desc Symmetric forward/backward Hessian (statsmodels.tools.numdiff.approx_hess2)
/ @param f:fn — scalar-valued callable
/ @param x:float|float[] — evaluation point
/ @param opts:dict — optional keys: epsilon (0n), return_grad (0b)
/ @return float[][]|dict — n x n Hessian, or `hess`grad dict if return_grad:1b
.opt.approx_hess2:{[f;x;opts]
  p:.opt._prep_nd[f;x;opts;`epsilon`return_grad];
  is_sc:p 0; xv:p 1;
  rg:.opt._get_opt[opts;`return_grad;0b];
  .opt.validate[-1h=type rg;"return_grad must be a boolean"];
  hv:.opt._get_eps[xv;is_sc;3f;.opt._get_opt[opts;`epsilon;0n]];
  f0:.opt._eval_scalar[f;xv];
  if[is_sc;
    g1:.opt._eval_scalar[f;xv+hv];
    gg1:.opt._eval_scalar[f;xv-hv];
    fpp:.opt._eval_scalar[f;(xv+hv)+hv];
    fmm:.opt._eval_scalar[f;(xv-hv)-hv];
    t1:((fpp-g1)-g1)+f0;
    t2:((fmm-gg1)-gg1)+f0;
    hm:enlist enlist (t1+t2)%2f*hv*hv;
    :$[rg;`hess`grad!(hm;(g1-f0)%hv);hm]];
  nn:count xv;
  gv:nn#0f; ggv:nn#0f;
  ii:0;
  while[ii<nn;
    xp:xv; xp[ii]+:hv ii; gv[ii]:.opt._eval_scalar[f;xp];
    xm:xv; xm[ii]-:hv ii; ggv[ii]:.opt._eval_scalar[f;xm];
    ii+:1];
  hm:nn#enlist nn#0f;
  ii:0;
  while[ii<nn;
    jj:ii;
    while[jj<nn;
      xp:xv; xp[ii]+:hv ii; xp[jj]+:hv jj;
      xm:xv; xm[ii]-:hv ii; xm[jj]-:hv jj;
      t1:((.opt._eval_scalar[f;xp]-gv ii)-gv jj)+f0;
      t2:((.opt._eval_scalar[f;xm]-ggv ii)-ggv jj)+f0;
      val:(t1+t2)%2f*(hv ii)*hv jj;
      hm[ii;jj]:val; hm[jj;ii]:val;
      jj+:1];
    ii+:1];
  $[rg;`hess`grad!(hm;(gv-f0)%hv);hm]
 };

/ @desc Centered 4-point Hessian (statsmodels.tools.numdiff.approx_hess3)
/ @param f:fn — scalar-valued callable
/ @param x:float|float[] — evaluation point
/ @param opts:dict — optional keys: epsilon (0n)
/ @return float[][] — n x n symmetric Hessian
.opt.approx_hess3:{[f;x;opts]
  p:.opt._prep_nd[f;x;opts;enlist `epsilon];
  is_sc:p 0; xv:p 1;
  hv:.opt._get_eps[xv;is_sc;4f;.opt._get_opt[opts;`epsilon;0n]];
  if[is_sc;
    fpp:.opt._eval_scalar[f;(xv+hv)+hv];
    fpm:.opt._eval_scalar[f;(xv+hv)-hv];
    fmp:.opt._eval_scalar[f;(xv-hv)+hv];
    fmm:.opt._eval_scalar[f;(xv-hv)-hv];
    :enlist enlist ((fpp-fpm)-fmp-fmm)%4f*hv*hv];
  nn:count xv;
  hm:nn#enlist nn#0f;
  ii:0;
  while[ii<nn;
    jj:ii;
    while[jj<nn;
      xpp:xv; xpp[ii]+:hv ii; xpp[jj]+:hv jj;
      xpm:xv; xpm[ii]+:hv ii; xpm[jj]-:hv jj;
      xmp:xv; xmp[ii]-:hv ii; xmp[jj]+:hv jj;
      xmm:xv; xmm[ii]-:hv ii; xmm[jj]-:hv jj;
      val:((.opt._eval_scalar[f;xpp]-.opt._eval_scalar[f;xpm])-(.opt._eval_scalar[f;xmp]-.opt._eval_scalar[f;xmm]))%4f*(hv ii)*hv jj;
      hm[ii;jj]:val; hm[jj;ii]:val;
      jj+:1];
    ii+:1];
  hm
 };

/ @desc Symmetric finite-difference Hessian (wrapper over .opt.approx_hess3)
/ @param f:fn — scalar-valued callable
/ @param x:float|float[] — evaluation point
/ @return float[][] — n x n symmetric Hessian
.opt.hess:{[f;x]
  .opt.approx_hess3[f;x;()!()]
 };

/=============================================================================
/ 2. 1D root finding (.opt.brent, .opt.brentq_expanding)
/=============================================================================

/ @desc Brent-Dekker scalar root finder on bracket [lo; hi]
/ @param f:fn — scalar callable
/ @param lo:float — bracket endpoint a
/ @param hi:float — bracket endpoint b
/ @param opts:dict — optional keys: xtol (1e-12), rtol (4*eps), maxiter (100)
/ @return dict — `x`fval`converged`iterations`message
.opt.brent:{[f;lo;hi;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  .opt.validate[.opt._is_fin_scalar lo;"lo must be a finite numeric scalar"];
  .opt.validate[.opt._is_fin_scalar hi;"hi must be a finite numeric scalar"];
  .opt._check_opts[opts;`xtol`rtol`maxiter];
  xtol:.opt._get_opt[opts;`xtol;1e-12];
  rtol:.opt._get_opt[opts;`rtol;4f*.opt._EPS];
  maxit:.opt._get_opt[opts;`maxiter;100];
  .opt.validate[.opt._is_fin_scalar xtol;"xtol must be a finite positive scalar"];
  xtol:`float$xtol;
  .opt.validate[xtol>0f;"xtol must be positive"];
  .opt.validate[.opt._is_fin_scalar rtol;"rtol must be a finite non-negative scalar"];
  rtol:`float$rtol;
  .opt.validate[rtol>=0f;"rtol must be non-negative"];
  .opt.validate[.opt._is_fin_int maxit;"maxiter must be a finite non-negative integer"];
  maxit:`long$maxit;
  .opt.validate[maxit>=0;"maxiter must be non-negative"];
  xpre:`float$lo; xcur:`float$hi;
  fpre:.opt._eval_scalar[f;xpre];
  fcur:.opt._eval_scalar[f;xcur];
  if[fpre=0f; :`x`fval`converged`iterations`message!(xpre;0f;1b;0;"converged")];
  if[fcur=0f; :`x`fval`converged`iterations`message!(xcur;0f;1b;0;"converged")];
  / Compare signs directly so large opposite-sign endpoints do not overflow fpre*fcur
  .opt.validate[(fpre>0f)<>fcur>0f;"f(lo) and f(hi) must have opposite signs"];
  xblk:0f; fblk:0f; spre:0f; scur:0f;
  it:0;
  while[it<maxit;
    it+:1;
    if[(fpre<>0f) and (fcur<>0f) and (fpre>0f)<>fcur>0f;
      xblk:xpre; fblk:fpre; spre:xcur-xpre; scur:spre];
    if[.opt._lt[abs fblk;abs fcur];
      xpre:xcur; xcur:xblk; xblk:xpre;
      fpre:fcur; fcur:fblk; fblk:fpre];
    delta:0.5*xtol+rtol*abs xcur;
    sbis:0.5*xblk-xcur;
    if[(fcur=0f) or .opt._lt[abs sbis;delta];
      :`x`fval`converged`iterations`message!(xcur;fcur;1b;it;"converged")];
    use_interp:0b;
    if[.opt._lt[delta;abs spre] and .opt._lt[abs fcur;abs fpre];
      stry:$[.opt._eq[xpre;xblk];
        neg fcur*(xcur-xpre)%fcur-fpre;
        [dpre:(fpre-fcur)%xpre-xcur;
         dblk:(fblk-fcur)%xblk-xcur;
         neg fcur*((fblk*dblk)-fpre*dpre)%(dblk*dpre)*fblk-fpre]];
      if[(not null stry) and (0w>abs stry) and .opt._lt[2f*abs stry;(abs spre)&(3f*abs sbis)-delta];
        spre:scur; scur:stry; use_interp:1b]];
    if[not use_interp; spre:sbis; scur:sbis];
    xpre:xcur; fpre:fcur;
    xcur+:$[.opt._lt[delta;abs scur];scur;$[sbis>0f;delta;neg delta]];
    raw:f xcur;
    if[not .opt._is_fin_scalar raw;
      :`x`fval`converged`iterations`message!(xcur;0n;0b;it;"non-finite function value")];
    fcur:`float$raw;
    if[fcur=0f;
      :`x`fval`converged`iterations`message!(xcur;0f;1b;it;"converged")]];
  `x`fval`converged`iterations`message!(xcur;fcur;0b;maxit;"maximum iterations reached")
 };

/ Probe three interior fractions when an initial endpoint returns NaN
.opt._probe_non_nan:{[f;base;delta]
  fr:0.25 0.5 0.75;
  ii:0;
  val:0n;
  while[(ii<3) and null val;
    val:.opt._try_eval[f;base+delta*fr ii];
    ii+:1];
  val
 };

/ @desc Expanding-bracket Brent root finder (statsmodels.tools.rootfinding.brentq_expanding)
/ @param f:fn — monotonic scalar callable
/ @param opts:dict — optional keys: low, upp, xtol, start_low, start_upp, increasing, max_it, maxiter_bq, factor, full_output
/ @return float|dict — root scalar, or full result dictionary if full_output:1b
.opt.brentq_expanding:{[f;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  .opt._check_opts[opts;`low`upp`xtol`start_low`start_upp`increasing`max_it`maxiter_bq`factor`full_output];
  low_o:.opt._get_opt[opts;`low;0n];
  upp_o:.opt._get_opt[opts;`upp;0n];
  xtol:.opt._get_opt[opts;`xtol;1e-5];
  sl_o:.opt._get_opt[opts;`start_low;0n];
  su_o:.opt._get_opt[opts;`start_upp;0n];
  inc_o:.opt._get_opt[opts;`increasing;0N];
  max_it:.opt._get_opt[opts;`max_it;100];
  maxit_bq:.opt._get_opt[opts;`maxiter_bq;100];
  factor:.opt._get_opt[opts;`factor;10f];
  full_o:.opt._get_opt[opts;`full_output;0b];
  has_low:not .opt._is_missing low_o;
  has_upp:not .opt._is_missing upp_o;
  has_sl:not .opt._is_missing sl_o;
  has_su:not .opt._is_missing su_o;
  has_inc:not .opt._is_missing inc_o;
  if[has_low; .opt.validate[.opt._is_fin_scalar low_o;"low must be a finite numeric scalar"]; low_o:`float$low_o];
  if[has_upp; .opt.validate[.opt._is_fin_scalar upp_o;"upp must be a finite numeric scalar"]; upp_o:`float$upp_o];
  if[has_sl; .opt.validate[.opt._is_fin_scalar sl_o;"start_low must be a finite numeric scalar"]; sl_o:`float$sl_o; .opt.validate[sl_o<=0f;"start_low must be non-positive"]];
  if[has_su; .opt.validate[.opt._is_fin_scalar su_o;"start_upp must be a finite numeric scalar"]; su_o:`float$su_o; .opt.validate[su_o>=0f;"start_upp must be non-negative"]];
  if[has_inc; .opt.validate[-1h=type inc_o;"increasing must be a boolean or null"]];
  .opt.validate[.opt._is_fin_scalar xtol;"xtol must be a finite positive scalar"];
  xtol:`float$xtol;
  .opt.validate[xtol>0f;"xtol must be positive"];
  .opt.validate[.opt._is_fin_int max_it;"max_it must be a finite non-negative integer"];
  max_it:`long$max_it;
  .opt.validate[max_it>=0;"max_it must be non-negative"];
  .opt.validate[.opt._is_fin_int maxit_bq;"maxiter_bq must be a finite positive integer"];
  maxit_bq:`long$maxit_bq;
  .opt.validate[maxit_bq>=1;"maxiter_bq must be at least 1"];
  .opt.validate[.opt._is_fin_scalar factor;"factor must be a finite scalar > 1"];
  factor:`float$factor;
  .opt.validate[factor>1f;"factor must be greater than 1"];
  .opt.validate[-1h=type full_o;"full_output must be a boolean"];
  lf:$[has_low;low_o;0n];
  rt:$[has_upp;upp_o;0n];
  su:$[has_upp;upp_o;has_su;su_o;1f];
  sl:$[has_low;low_o;has_sl;sl_o;-1f&su-1f];
  if[not has_upp; su:su|sl+1f];
  inc:$[has_inc;inc_o;0b];
  if[((not has_low) or not has_upp) and not has_inc;
    f_low:.opt._try_eval[f;sl];
    f_upp:.opt._try_eval[f;su];
    / Handle symmetric-around-zero functions (e.g. F/chi2 effect size)
    if[(not null f_low) and (not null f_upp) and (1e-15>abs f_upp-f_low) and .opt._eq[sl;-1f] and .opt._eq[su;1f];
      sl:1e-8;
      f_low:.opt._try_eval[f;sl]];
    delta:su-sl;
    if[null f_low;
      f_low:.opt._probe_non_nan[f;sl;delta];
      .opt.validate[not null f_low;"could not determine whether function is increasing"]];
    if[null f_upp;
      f_upp:.opt._probe_non_nan[f;su;delta];
      .opt.validate[not null f_upp;"could not determine whether function is increasing"]];
    inc:.opt._lt[f_low;f_upp];
    has_inc:1b];
  if[not inc;
    tmp:sl; sl:su; su:tmp;
    tmp:lf; lf:rt; rt:tmp];
  nit:0;
  if[(null lf) and sl<>0f;
    lf:sl;
    go:1b;
    while[go;
      fl:.opt._try_eval[f;lf];
      $[(not null fl) and fl>0f;
        [rt:lf; lf*:factor; $[nit>=max_it;go:0b;nit+:1]];
        go:0b]]];
  if[(null rt) and su<>0f;
    rt:su;
    go:1b;
    while[go;
      fu:.opt._try_eval[f;rt];
      $[(not null fu) and fu<0f;
        [lf:rt; rt*:factor; $[nit>=max_it;go:0b;nit+:1]];
        go:0b]]];
  if[nit>=max_it;
    .opt.validate[not (null .opt._try_eval[f;sl]) and null .opt._try_eval[f;su];
      "max_it reached with NaN function values at both bounds"]];
  .opt.validate[(not null lf) and not null rt;"failed to bracket root"];
  res:.opt.brent[f;lf;rt;`xtol`maxiter!(xtol;maxit_bq)];
  if[not full_o; :res`x];
  res,(`iterations_expand`start_bounds`brentq_bounds`increasing!(nit;(sl;su);(lf;rt);$[has_inc;inc;0N]))
 };

/=============================================================================
/ 3. 1D bounded minimisation (.opt.min1)
/=============================================================================

/ @desc Bounded scalar minimiser via Brent's parabolic/golden method on [lo; hi]
/ @param f:fn — scalar callable
/ @param lo:float — lower bound
/ @param hi:float — upper bound
/ @param opts:dict — optional keys: xatol (1e-8), maxiter (500)
/ @return dict — `x`fval`converged`iterations`message
.opt.min1:{[f;lo;hi;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  .opt.validate[.opt._is_fin_scalar lo;"lo must be a finite numeric scalar"];
  .opt.validate[.opt._is_fin_scalar hi;"hi must be a finite numeric scalar"];
  aa:`float$lo; bb:`float$hi;
  .opt.validate[.opt._le[aa;bb];"lo must be <= hi"];
  .opt._check_opts[opts;`xatol`maxiter];
  xatol:.opt._get_opt[opts;`xatol;1e-8];
  maxit:.opt._get_opt[opts;`maxiter;500];
  .opt.validate[.opt._is_fin_scalar xatol;"xatol must be a finite positive scalar"];
  xatol:`float$xatol;
  .opt.validate[xatol>0f;"xatol must be positive"];
  .opt.validate[.opt._is_fin_int maxit;"maxiter must be a finite positive integer"];
  maxit:`long$maxit;
  .opt.validate[maxit>=1;"maxiter must be at least 1"];
  seps:sqrt .opt._EPS;
  gm:0.5*3f-sqrt 5f;
  fulc:aa+gm*bb-aa;
  nfc:fulc; xf:fulc;
  rat:0f; ee:0f;
  fx:.opt._try_eval[f;xf];
  num:1;
  ffulc:fx; fnfc:fx;
  xm:0.5*aa+bb;
  tol1:(seps*abs xf)+xatol%3f;
  tol2:2f*tol1;
  flag:0;
  go:.opt._is_fin_scalar fx;
  while[go and .opt._lt[tol2-0.5*bb-aa;abs xf-xm];
    gld:1b;
    if[.opt._lt[tol1;abs ee];
      gld:0b;
      rr:(xf-nfc)*fx-ffulc;
      qq:(xf-fulc)*fx-fnfc;
      pp:((xf-fulc)*qq)-(xf-nfc)*rr;
      qq:2f*qq-rr;
      if[qq>0f; pp:neg pp];
      qq:abs qq;
      rr:ee;
      ee:rat;
      $[.opt._lt[abs pp;abs 0.5*qq*rr] and .opt._lt[qq*aa-xf;pp] and .opt._lt[pp;qq*bb-xf];
        [rat:pp%qq;
         xx:xf+rat;
         if[.opt._lt[xx-aa;tol2] or .opt._lt[bb-xx;tol2];
           si:$[(xm-xf)>=0f;1f;-1f];
           rat:tol1*si]];
        gld:1b]];
    if[gld;
      ee:$[.opt._le[xm;xf];aa-xf;bb-xf];
      rat:gm*ee];
    si:$[rat>=0f;1f;-1f];
    xx:xf+si*tol1|abs rat;
    fu:.opt._try_eval[f;xx];
    num+:1;
    if[not .opt._is_fin_scalar fu; flag:2; go:0b];
    if[go;
      $[.opt._le[fu;fx];
        [$[.opt._le[xf;xx];aa:xf;bb:xf];
         fulc:nfc; ffulc:fnfc;
         nfc:xf; fnfc:fx;
         xf:xx; fx:fu];
        [$[.opt._lt[xx;xf];aa:xx;bb:xx];
         $[.opt._le[fu;fnfc] or .opt._eq[nfc;xf];
           [fulc:nfc; ffulc:fnfc; nfc:xx; fnfc:fu];
           if[.opt._le[fu;ffulc] or .opt._eq[fulc;xf] or .opt._eq[fulc;nfc];
             fulc:xx; ffulc:fu]]]];
      xm:0.5*aa+bb;
      tol1:(seps*abs xf)+xatol%3f;
      tol2:2f*tol1;
      if[num>=maxit; flag:1; go:0b]]];
  if[not (.opt._is_fin_scalar xf) and .opt._is_fin_scalar fx; flag:2];
  msg:$[flag=0;"converged";flag=1;"maximum iterations reached";"non-finite function value"];
  `x`fval`converged`iterations`message!(xf;fx;flag=0;num;msg)
 };
