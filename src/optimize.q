/ optimize.q — Numerical differentiation, root-finding and minimisation
/ qstats: Statistical Testing & Diagnostics for Q/kdb+
/ License: MIT
/ Namespace: .opt

.opt._EPS:2.220446049250313e-16;
/ Exact IEEE-754 float comparisons (bypassing q's 2^-43 tolerance and 0n ordering)
.opt._lt:{[a;b]
  af:`float$a; bf:`float$b;
  if[(null af) or null bf; :0b];
  if[0w=abs af; :(af<0f) and bf>-0w];
  if[0w=abs bf; :bf>0f];
  0f>af-bf
 };
.opt._le:{[a;b]
  af:`float$a; bf:`float$b;
  if[(null af) or null bf; :0b];
  if[0w=abs af; :(af<0f) or bf=0w];
  if[0w=abs bf; :bf>0f];
  0f>=af-bf
 };
.opt._eq:{[a;b]
  af:`float$a; bf:`float$b;
  if[(null af) or null bf; :0b];
  if[(0w=abs af) or 0w=abs bf; :af=bf];
  0f=af-bf
 };
/ Overflow-safe half-difference and midpoint preserving subnormal precision
.opt._hdiff:{[a;b] d:a-b; $[0w=abs d;(0.5*a)-0.5*b;0.5*d]};
.opt._hsum:{[a;b] s:a+b; $[0w=abs s;(0.5*a)+0.5*b;0.5*s]};
.opt._diff_div:{[a;b;d] df:a-b; $[any 0w=abs df;(a%d)-b%d;df%d]};
.opt._hess_div:{[num;c;hi;hj] den:c*hi*hj; $[(0f=den) or 0w=den;((num%c)%hi)%hj;num%den]};

.opt.validate:{[chk;msg]
  if[not chk;'`$"invalid_arg: ",msg];
 };

/ Internal type, finiteness, and options validators
.opt._is_callable:{[fn] ((type fn) within 100 111h) and not fn~(::)};
.opt._is_num_atom:{[v] (0>type v) and (abs type v) within 5 9h};
.opt._is_fin_int:{[v]
  t:type v;
  if[t in -5 -6 -7h; :(not null v) and not .la._has_int_inf v];
  if[t in -8 -9h;
    fv:`float$v;
    :(not null fv) and (0w>abs fv) and .opt._le[abs fv;9007199254740992f] and .opt._eq[fv;floor fv]];
  0b
 };
.opt._is_fin_vec:{[v]
  if[(not .la._is_num_vec v) or (0=count v) or .la._has_int_inf v; :0b];
  fv:`float$v;
  not any (null fv) or 0w=abs fv
 };
.opt._is_missing:{[v]
  $[v~(::);1b;.opt._is_num_atom v;null v;0b]
 };
.opt._opt_keys:{[opts]
  .opt.validate[$[99h=type opts;(98h<>type key opts) and 98h<>type value opts;0b];"opts must be a dictionary"];
  ks:key opts;
  .opt.validate[$[0=count ks;(type ks) in 0 11h;11h=type ks];"opts keys must be symbols"];
  if[0<count ks; .opt.validate[(count ks)=count distinct ks;"duplicate option key(s)"]];
  ks
 };
.opt._check_opts:{[opts;allowed]
  ks:.opt._opt_keys opts;
  if[0<count ks;.opt.validate[all ks in allowed;"unknown option(s)"]];
  opts
 };
.opt._get_opt:{[opts;k;dflt] $[k in key opts;opts k;dflt]};
.opt._fin_flt:{[v;nm]
  .opt.validate[.dist._is_finite_scalar v;nm," must be a finite numeric scalar"];
  `float$v
 };
.opt._opt_bool:{[opts;k;dflt]
  v:.opt._get_opt[opts;k;dflt];
  .opt.validate[-1h=type v;(string k)," must be a boolean"];
  v
 };
.opt._opt_flt_gt:{[opts;k;dflt;lo]
  v:.opt._fin_flt[.opt._get_opt[opts;k;dflt];string k];
  .opt.validate[.opt._lt[lo;v];(string k)," must be > ",string lo];
  v
 };
.opt._opt_int_ge:{[opts;k;dflt;lo]
  v:.opt._get_opt[opts;k;dflt];
  .opt.validate[.opt._is_fin_int v;(string k)," must be a finite integer"];
  vi:`long$v;
  .opt.validate[vi>=lo;(string k)," must be >= ",string lo];
  vi
 };

.opt._eval_scalar:{[fn;xv]
  y:fn xv;
  .opt.validate[.dist._is_finite_scalar y;"function must return a finite numeric scalar"];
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
  .opt.validate[.opt._is_num_atom y;"function must return a numeric scalar"];
  $[.la._has_int_inf y;0n;`float$y]
 };

/ Step size matching statsmodels.tools.numdiff._get_epsilon(x, s, epsilon, n)
.opt._get_eps:{[xv;is_sc;s;eps_opt]
  if[.opt._is_missing eps_opt; :(.opt._EPS xexp 1f%s)*0.1|abs xv];
  if[.dist._is_finite_scalar eps_opt;
    ev:`float$eps_opt;
    .opt.validate[ev>0f;"epsilon must be positive"];
    :$[is_sc;ev;(count xv)#ev]];
  .opt.validate[(not is_sc) and .opt._is_fin_vec eps_opt;"epsilon must be a positive finite scalar or vector matching x"];
  ev:`float$eps_opt;
  .opt.validate[(count ev)=count xv;"epsilon length must match x"];
  .opt.validate[all ev>0f;"epsilon must be positive"];
  ev
 };

/ Validate (f; x; opts) for finite-difference routines and unify scalar/vector x
.opt._prep_nd:{[fn;x;opts;allowed]
  .opt.validate[.opt._is_callable fn;"f must be callable"];
  .opt._check_opts[opts;allowed];
  is_sc:.dist._is_finite_scalar x;
  .opt.validate[is_sc or .opt._is_fin_vec x;"x must be a finite numeric scalar or non-empty vector"];
  f1:$[is_sc;{[g;v] g first v}[fn;];fn];
  (is_sc;f1;`float$x)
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
  is_sc:p 0; fn:p 1; x0:p 2;
  ctr:.opt._opt_bool[opts;`centered;0b];
  hv:.opt._get_eps[x0;is_sc;$[ctr;3f;2f];.opt._get_opt[opts;`epsilon;0n]];
  if[ctr; hv*:0.5; .opt.validate[all hv>0f;"epsilon too small for centered difference"]];
  xv:$[is_sc;enlist x0;x0]; hv:$[is_sc;enlist hv;hv];
  f0:fn xv;
  f_sc:.dist._is_finite_scalar f0;
  f_vc:.opt._is_fin_vec f0;
  .opt.validate[f_sc or f_vc;"f(x) must return a finite numeric scalar or non-empty vector"];
  nn:count xv;
  f0f:`float$f0;
  ev:$[f_sc;.opt._eval_scalar[fn;];.opt._eval_vec[fn;;count f0f]];
  jcols:();
  ii:0;
  while[ii<nn;
    xp:xv; xp[ii]+:hv ii;
    fp:ev xp;
    d:$[ctr;[xm:xv; xm[ii]-:hv ii; .opt._diff_div[fp;ev xm;2f*hv ii]];
            .opt._diff_div[fp;f0f;hv ii]];
    jcols,:enlist d;
    ii+:1];
  if[is_sc; :first jcols];
  $[f_sc;raze jcols;flip jcols]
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
  is_sc:p 0; fn:p 1; x0:p 2;
  rg:.opt._opt_bool[opts;`return_grad;0b];
  hv:.opt._get_eps[x0;is_sc;3f;.opt._get_opt[opts;`epsilon;0n]];
  xv:$[is_sc;enlist x0;x0]; hv:$[is_sc;enlist hv;hv];
  f0:.opt._eval_scalar[fn;xv];
  nn:count xv;
  gv:nn#0f;
  ii:0;
  while[ii<nn;
    xp:xv; xp[ii]+:hv ii;
    gv[ii]:.opt._eval_scalar[fn;xp];
    ii+:1];
  hm:nn#enlist nn#0f;
  ii:0;
  while[ii<nn;
    jj:ii;
    while[jj<nn;
      xp:xv; xp[ii]+:hv ii; xp[jj]+:hv jj;
      val:.opt._hess_div[((.opt._eval_scalar[fn;xp]-gv ii)-gv jj)+f0;1f;hv ii;hv jj];
      hm[ii;jj]:val; hm[jj;ii]:val;
      jj+:1];
    ii+:1];
  gr:(gv-f0)%hv;
  $[rg;`hess`grad!(hm;$[is_sc;first gr;gr]);hm]
 };

/ @desc Symmetric forward/backward Hessian (statsmodels.tools.numdiff.approx_hess2)
/ @param f:fn — scalar-valued callable
/ @param x:float|float[] — evaluation point
/ @param opts:dict — optional keys: epsilon (0n), return_grad (0b)
/ @return float[][]|dict — n x n Hessian, or `hess`grad dict if return_grad:1b
.opt.approx_hess2:{[f;x;opts]
  p:.opt._prep_nd[f;x;opts;`epsilon`return_grad];
  is_sc:p 0; fn:p 1; x0:p 2;
  rg:.opt._opt_bool[opts;`return_grad;0b];
  hv:.opt._get_eps[x0;is_sc;3f;.opt._get_opt[opts;`epsilon;0n]];
  xv:$[is_sc;enlist x0;x0]; hv:$[is_sc;enlist hv;hv];
  f0:.opt._eval_scalar[fn;xv];
  nn:count xv;
  gv:nn#0f; ggv:nn#0f;
  ii:0;
  while[ii<nn;
    xp:xv; xp[ii]+:hv ii; gv[ii]:.opt._eval_scalar[fn;xp];
    xm:xv; xm[ii]-:hv ii; ggv[ii]:.opt._eval_scalar[fn;xm];
    ii+:1];
  hm:nn#enlist nn#0f;
  ii:0;
  while[ii<nn;
    jj:ii;
    while[jj<nn;
      xp:xv; xp[ii]+:hv ii; xp[jj]+:hv jj;
      xm:xv; xm[ii]-:hv ii; xm[jj]-:hv jj;
      num:((((((.opt._eval_scalar[fn;xp]-gv ii)-gv jj)+f0)+.opt._eval_scalar[fn;xm])-ggv ii)-ggv jj)+f0;
      val:.opt._hess_div[num;2f;hv ii;hv jj];
      hm[ii;jj]:val; hm[jj;ii]:val;
      jj+:1];
    ii+:1];
  gr:(gv-f0)%hv;
  $[rg;`hess`grad!(hm;$[is_sc;first gr;gr]);hm]
 };

/ @desc Centered 4-point Hessian (statsmodels.tools.numdiff.approx_hess3)
/ @param f:fn — scalar-valued callable
/ @param x:float|float[] — evaluation point
/ @param opts:dict — optional keys: epsilon (0n)
/ @return float[][] — n x n symmetric Hessian
.opt.approx_hess3:{[f;x;opts]
  p:.opt._prep_nd[f;x;opts;enlist `epsilon];
  is_sc:p 0; fn:p 1; x0:p 2;
  hv:.opt._get_eps[x0;is_sc;4f;.opt._get_opt[opts;`epsilon;0n]];
  xv:$[is_sc;enlist x0;x0]; hv:$[is_sc;enlist hv;hv];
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
      fpp:.opt._eval_scalar[fn;xpp];
      fpm:.opt._eval_scalar[fn;xpm];
      fmp:.opt._eval_scalar[fn;xmp];
      fmm:.opt._eval_scalar[fn;xmm];
      val:.opt._hess_div[(fpp-fpm)-(fmp-fmm);4f;hv ii;hv jj];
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
  xpre:.opt._fin_flt[lo;"lo"];
  xcur:.opt._fin_flt[hi;"hi"];
  .opt._check_opts[opts;`xtol`rtol`maxiter];
  xtol:.opt._opt_flt_gt[opts;`xtol;1e-12;0f];
  rtol:.opt._fin_flt[.opt._get_opt[opts;`rtol;4f*.opt._EPS];"rtol"];
  .opt.validate[.opt._le[4f*.opt._EPS;rtol];"rtol must be >= 4*eps"];
  maxit:.opt._opt_int_ge[opts;`maxiter;100;0];
  fpre:.opt._try_eval[f;xpre];
  .opt.validate[not null fpre;"f(lo) must not be null"];
  fcur:.opt._try_eval[f;xcur];
  .opt.validate[not null fcur;"f(hi) must not be null"];
  if[fpre=0f; :`x`fval`converged`iterations`message!(xpre;0f;1b;0;"converged")];
  if[fcur=0f; :`x`fval`converged`iterations`message!(xcur;0f;1b;0;"converged")];
  / Compare signs directly so large opposite-sign endpoints do not overflow fpre*fcur
  .opt.validate[(fpre>0f)<>fcur>0f;"f(lo) and f(hi) must have opposite signs"];
  xblk:0f; fblk:0f; spre:0f; scur:0f;
  it:0;
  while[it<maxit;
    it+:1;
    if[(fpre<>0f) and (fcur<>0f) and (fpre>0f)<>fcur>0f;
      xblk:xpre; fblk:fpre;
      spre:xcur-xpre; scur:spre];
    if[.opt._lt[abs fblk;abs fcur];
      xpre:xcur; xcur:xblk; xblk:xpre;
      fpre:fcur; fcur:fblk; fblk:fpre];
    delta:(0.5*xtol)+(0.5*rtol)*abs xcur;
    sbis:.opt._hdiff[xblk;xcur];
    if[(fcur=0f) or .opt._lt[abs sbis;delta];
      :`x`fval`converged`iterations`message!(xcur;fcur;1b;it;"converged")];
    use_interp:0b;
    if[(0w>abs spre) and (all 0w>abs (fpre;fcur;fblk)) and .opt._lt[delta;abs spre] and .opt._lt[abs fcur;abs fpre];
      fs:max abs (fpre;fcur;fblk);
      fp:fpre%fs; fc:fcur%fs; fb:fblk%fs;
      dxp:.opt._hdiff[xpre;xcur];
      sec_stry:{[fc0;fp0;dx0;fcs;fps] r:dx0%.opt._hdiff[fc0;fp0]; $[0w>abs r;fc0*r;2f*dx0*fcs%fcs-fps]}[fcur;fpre;dxp;fc;fp];
      stry:$[.opt._eq[xpre;xblk] or fc=0f;
        sec_stry;
        [xs:(abs dxp)|abs sbis;
         dpre:(fp-fc)%dxp%xs;
         dblk:(fb-fc)%sbis%xs;
         2f*xs*neg fc*((fb*dblk)-fp*dpre)%(dblk*dpre)*fb-fp]];
      ok_bnd:$[(1e307<abs sbis) or 1e307<abs spre;
        .opt._lt[0.5*abs stry;(0.25*abs spre)&(0.75*abs sbis)-0.25*delta];
        .opt._lt[2f*abs stry;(abs spre)&(3f*abs sbis)-delta]];
      if[(not null stry) and (0w>abs stry) and (0f<>stry) and ok_bnd;
        spre:scur; scur:stry; use_interp:1b]];
    if[not use_interp; spre:sbis; scur:sbis];
    xpre:xcur; fpre:fcur;
    xcur+:$[.opt._lt[delta;abs scur];scur;$[sbis>0f;delta;neg delta]];
    fcur:.opt._try_eval[f;xcur];
    if[null fcur;
      :`x`fval`converged`iterations`message!(xcur;0n;0b;it;"non-finite function value")];
    if[fcur=0f;
      :`x`fval`converged`iterations`message!(xcur;0f;1b;it;"converged")]];
  `x`fval`converged`iterations`message!(xcur;fcur;0b;maxit;"maximum iterations reached")
 };

/ Probe three interior fractions when an initial endpoint returns NaN; returns (val; pt)
.opt._probe_non_nan:{[f;sl;su;at_upp]
  fr:0.25 0.5 0.75;
  ii:0;
  val:0n; pt:0n;
  while[(ii<3) and null val;
    w:fr ii;
    pt:$[at_upp;((1f-w)*su)+w*sl;((1f-w)*sl)+w*su];
    val:.opt._try_eval[f;pt];
    ii+:1];
  (val;pt)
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
  sl_o:.opt._get_opt[opts;`start_low;0n];
  su_o:.opt._get_opt[opts;`start_upp;0n];
  inc_o:.opt._get_opt[opts;`increasing;0N];
  has_low:not .opt._is_missing low_o;
  has_upp:not .opt._is_missing upp_o;
  has_sl:not .opt._is_missing sl_o;
  has_su:not .opt._is_missing su_o;
  has_inc:not .opt._is_missing inc_o;
  if[has_low; low_o:.opt._fin_flt[low_o;"low"]];
  if[has_upp; upp_o:.opt._fin_flt[upp_o;"upp"]];
  if[has_low and has_upp; .opt.validate[.opt._le[low_o;upp_o];"low must be <= upp"]];
  if[has_sl; sl_o:.opt._fin_flt[sl_o;"start_low"]; .opt.validate[.opt._le[sl_o;0f];"start_low must be non-positive"]];
  if[has_su; su_o:.opt._fin_flt[su_o;"start_upp"]; .opt.validate[.opt._le[0f;su_o];"start_upp must be non-negative"]];
  if[has_inc; .opt.validate[-1h=type inc_o;"increasing must be a boolean or null"]];
  xtol:.opt._opt_flt_gt[opts;`xtol;1e-5;0f];
  max_it:.opt._opt_int_ge[opts;`max_it;100;0];
  maxit_bq:.opt._opt_int_ge[opts;`maxiter_bq;100;1];
  factor:.opt._opt_flt_gt[opts;`factor;10f;1f];
  full_o:.opt._opt_bool[opts;`full_output;0b];
  lf:$[has_low;low_o;0n];
  rt:$[has_upp;upp_o;0n];
  su:$[has_upp;upp_o;has_su;su_o;1f];
  d_su:$[.opt._eq[su-1f;su];16f*.opt._EPS*abs su;1f];
  sl:$[has_low;low_o;has_sl;sl_o;-1f&su-d_su];
  if[not has_upp;
    d_sl:$[.opt._eq[sl+1f;sl];16f*.opt._EPS*abs sl;1f];
    su:su|sl+d_sl];
  if[(not has_low) or not has_upp;
    .opt.validate[(0w>abs sl) and (0w>abs su) and .opt._lt[sl;su];"start_low must be < start_upp"]];
  inc:$[has_inc;inc_o;0b];
  p_lf:0n; p_rt:0n;
  if[((not has_low) or not has_upp) and not has_inc;
    f_low:.opt._try_eval[f;sl];
    f_upp:.opt._try_eval[f;su];
    / Handle symmetric-around-zero functions only when both bounds are free and signs are not already opposite
    if[(not has_low) and (not has_upp) and (not null f_low) and (not null f_upp) and (0w>abs f_low) and (0w>abs f_upp) and (f_low<>0f) and (f_upp<>0f) and ((f_low>0f)=f_upp>0f) and (1e-15>abs f_upp-f_low) and .opt._eq[sl;-1f] and .opt._eq[su;1f];
      sl:1e-8;
      f_low:.opt._try_eval[f;sl]];
    if[null f_low;
      pr:.opt._probe_non_nan[f;sl;su;0b];
      f_low:pr 0; p_lf:pr 1;
      .opt.validate[not null f_low;"could not determine whether function is increasing"]];
    if[null f_upp;
      pr:.opt._probe_non_nan[f;sl;su;1b];
      f_upp:pr 0; p_rt:pr 1;
      .opt.validate[not null f_upp;"could not determine whether function is increasing"]];
    .opt.validate[not (0w=abs f_low) and .opt._eq[f_low;f_upp];"could not determine whether function is increasing"];
    inc:.opt._lt[f_low;f_upp];
    has_inc:1b];
  if[not inc;
    tmp:sl; sl:su; su:tmp;
    tmp:lf; lf:rt; rt:tmp;
    tmp:p_lf; p_lf:p_rt; p_rt:tmp];
  in_dom:{[hl;lo;hu;up;v] ((not hl) or .opt._le[lo;v]) and (not hu) or .opt._le[v;up]}[has_low;low_o;has_upp;upp_o;];
  nit:0;
  if[null lf;
    lf:sl;
    if[sl<>0f;
      go:1b;
      while[go;
        fl:.opt._try_eval[f;lf];
        $[(not null fl) and fl>0f;
          [nxt:lf*factor;
           $[(0w=abs nxt) or not in_dom nxt;
             [lf:0w; go:0b];
             [rt:lf; lf:nxt; $[nit>=max_it;go:0b;nit+:1]]]];
          go:0b]]]];
  if[null rt;
    rt:su;
    if[su<>0f;
      go:1b;
      while[go;
        fu:.opt._try_eval[f;rt];
        $[(not null fu) and fu<0f;
          [nxt:rt*factor;
           $[(0w=abs nxt) or not in_dom nxt;
             [rt:0w; go:0b];
             [lf:rt; rt:nxt; $[nit>=max_it;go:0b;nit+:1]]]];
          go:0b]]]];
  if[nit>=max_it;
    .opt.validate[not (null .opt._try_eval[f;sl]) and null .opt._try_eval[f;su];
      "max_it reached with NaN function values at both bounds"]];
  .opt.validate[(not null lf) and (not null rt) and (0w>abs lf) and (0w>abs rt) and (in_dom lf) and in_dom rt;"failed to bracket root"];
  if[(not null p_lf) and null .opt._try_eval[f;lf]; lf:p_lf];
  if[(not null p_rt) and null .opt._try_eval[f;rt]; rt:p_rt];
  res:.opt.brent[f;lf;rt;`xtol`maxiter!(xtol;maxit_bq)];
  if[not full_o;
    .opt.validate[res`converged;"brentq_expanding failed to converge: ",res`message];
    :res`x];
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
  aa:.opt._fin_flt[lo;"lo"];
  bb:.opt._fin_flt[hi;"hi"];
  .opt.validate[.opt._le[aa;bb];"lo must be <= hi"];
  .opt._check_opts[opts;`xatol`maxiter];
  xatol:.opt._opt_flt_gt[opts;`xatol;1e-8;0f];
  maxit:.opt._opt_int_ge[opts;`maxiter;500;1];
  seps:sqrt .opt._EPS;
  gm:0.5*3f-sqrt 5f;
  fulc:aa|bb&$[0w=abs bb-aa;((1f-gm)*aa)+gm*bb;aa+gm*bb-aa];
  nfc:fulc; xf:fulc;
  rat:0f; ee:0f;
  fx:.opt._try_eval[f;xf];
  num:1;
  ffulc:fx; fnfc:fx;
  xm:aa|bb&.opt._hsum[aa;bb];
  halfw:.opt._hdiff[bb;aa];
  tol1:(seps*abs xf)+xatol%3f;
  tol2:2f*tol1;
  flag:0;
  go:.dist._is_finite_scalar fx;
  if[go and (num>=maxit) and .opt._lt[tol2-halfw;abs xf-xm]; flag:1; go:0b];
  while[go and .opt._lt[tol2-halfw;abs xf-xm];
    gld:1b;
    if[.opt._lt[tol1;abs ee];
      rr:ee; ee:rat;
      dn:.opt._hdiff[xf;nfc]; df:.opt._hdiff[xf;fulc];
      fn_d:.opt._hdiff[fx;ffulc]; ff_d:.opt._hdiff[fx;fnfc];
      xs:(abs dn)|abs df; fs:(abs fn_d)|abs ff_d;
      if[(xs>0f) and fs>0f;
        dns:dn%xs; dfs:df%xs;
        r_s:dns*fn_d%fs;
        q_s:dfs*ff_d%fs;
        pp:(dfs*q_s)-dns*r_s;
        qq:2f*q_s-r_s;
        if[qq>0f; pp:neg pp];
        qq:abs qq;
        if[(not null pp) and (not null qq) and (qq>0f) and 0w>abs pp;
          dh_lo:.opt._hdiff[aa;xf]; dh_hi:.opt._hdiff[bb;xf];
          p_step:xs*pp%qq;
          if[(not null p_step) and (0w>abs p_step) and .opt._lt[abs p_step;abs 0.25*rr] and .opt._lt[dh_lo;p_step] and .opt._lt[p_step;dh_hi];
            rat:2f*p_step;
            xx:xf+rat;
            if[.opt._lt[xx-aa;tol2] or .opt._lt[bb-xx;tol2];
              si:$[.opt._le[0f;xm-xf];1f;-1f];
              rat:tol1*si];
            gld:0b]]]];
    if[gld;
      $[.opt._le[xm;xf];
        [dh:.opt._hdiff[aa;xf]; ee:aa-xf; rat:$[0w=abs ee;(2f*gm)*dh;gm*ee]];
        [dh:.opt._hdiff[bb;xf]; ee:bb-xf; rat:$[0w=abs ee;(2f*gm)*dh;gm*ee]]]];
    si:$[rat>=0f;1f;-1f];
    xx:xf+si*tol1|abs rat;
    fu:.opt._try_eval[f;xx];
    num+:1;
    if[not .dist._is_finite_scalar fu; flag:2; go:0b];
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
      xm:aa|bb&.opt._hsum[aa;bb];
      halfw:.opt._hdiff[bb;aa];
      tol1:(seps*abs xf)+xatol%3f;
      tol2:2f*tol1;
      if[num>=maxit; flag:1; go:0b]]];
  if[not (.dist._is_finite_scalar xf) and .dist._is_finite_scalar fx; flag:2];
  msg:$[flag=0;"converged";flag=1;"maximum iterations reached";"non-finite function value"];
  `x`fval`converged`iterations`message!(xf;fx;flag=0;num;msg)
 };

/=============================================================================
/ 4. Core multivariate optimisers
/=============================================================================

.opt._opt_cb:{[opts]
  cb:.opt._get_opt[opts;`callback;(::)];
  if[not cb~(::); .opt.validate[.opt._is_callable cb;"callback must be callable or (::)"]];
  if[100h=type cb; .opt.validate[1=count (value cb)1;"callback must take one argument"]];
  cb
 };

.opt._prep_x0:{[x0]
  .opt.validate[.opt._is_fin_vec x0;"x0 must be a non-empty finite numeric vector"];
  `float$x0
 };

/ A full-width secant can vanish when both ends of the box have the same value.
/ Extrapolate two feasible slopes to the current coordinate.
.opt._edge_slope:{[fn;xv;ii;step;f0;bnds]
  xi:xv ii;
  lo:bnds[0;ii]; hi:bnds[1;ii];
  if[.opt._eq[lo;hi]; :0f];
  room:$[(hi-xi)>=xi-lo;hi-xi;lo-xi];
  dx:(signum room)*step&0.5*abs room;
  p1:lo|hi&xi+dx;
  p2:lo|hi&xi+2f*dx;
  if[0f=p2-xi; p2:$[room>0f;hi;lo]];
  v2:.opt._try_eval[fn;@[xv;ii;:;p2]];
  d2:.opt._diff_div[v2;f0;p2-xi];
  if[(0f=p1-xi) or 0f=p2-p1; :d2];
  v1:.opt._try_eval[fn;@[xv;ii;:;p1]];
  d1:.opt._diff_div[v1;f0;p1-xi];
  if[not .dist._is_finite_scalar d2; :d1];
  if[not .dist._is_finite_scalar d1; :d2];
  d1+((p1-xi)%p2-p1)*d1-d2
 };

/ Evaluate gradient safely: signals invalid_arg on bad shape/type; returns `float$() on non-finite values.
/ When g is (::), computes centered FD with one-sided fallback if one side hits a non-finite boundary.
.opt._try_fd_g:{[fn;xv;nn;eps_o;bnds]
  hv:.opt._get_eps[xv;0b;3f;eps_o];
  hv*:0.5;
  .opt.validate[all hv>0f;"epsilon too small for centered difference"];
  f0:.opt._try_eval[fn;xv];
  if[not .dist._is_finite_scalar f0; :`float$()];
  gr:nn#0f;
  ii:0;
  while[ii<nn;
    hp:hv ii;
    if[(0f=(xv[ii]+hp)-xv ii) or 0f=xv[ii]-(xv[ii]-hp);
      hp:0.5*.opt._get_eps[xv ii;1b;3f;0n]];
    xp:xv; xp[ii]+:hp;
    xm:xv; xm[ii]-:hp;
    edge:0b;
    if[count bnds;
      edge:.opt._lt[xm ii;bnds[0;ii]] or .opt._lt[bnds[1;ii];xp ii]];
    $[edge;
      gr[ii]:.opt._edge_slope[fn;xv;ii;hp;f0;bnds];
      [fp:.opt._try_eval[fn;xp];
       fm:.opt._try_eval[fn;xm];
       gr[ii]:$[.dist._is_finite_scalar[fp] and .dist._is_finite_scalar fm;
         .opt._diff_div[fp;fm;$[.opt._is_missing eps_o;2f*hp;xp[ii]-xm ii]];
         .dist._is_finite_scalar fp;
         .opt._diff_div[fp;f0;xp[ii]-xv ii];
         .dist._is_finite_scalar fm;
         .opt._diff_div[f0;fm;xv[ii]-xm ii];
         0n]]];
    ii+:1];
  if[any (null gr) or 0w=abs gr; :`float$()];
  gr
 };

.opt._try_eval_g:{[fn;gfn;xv;nn;eps_o]
  if[gfn~(::); :.opt._try_fd_g[fn;xv;nn;eps_o;()]];
  gv:gfn xv;
  .opt.validate[(.la._is_num_vec gv) and nn=count gv;"gradient must return a numeric vector matching x"];
  if[.la._has_int_inf gv; :`float$()];
  gf:`float$gv;
  if[any (null gf) or 0w=abs gf; :`float$()];
  gf
 };

.opt._try_eval_h:{[fn;hfn;xv;nn]
  if[hfn~(::);
    hv:.opt._get_eps[xv;0b;4f;0n];
    hm:nn#enlist nn#0f;
    ii:0;
    while[ii<nn;
      jj:ii;
      while[jj<nn;
        xpp:xv; xpp[ii]+:hv ii; xpp[jj]+:hv jj;
        xpm:xv; xpm[ii]+:hv ii; xpm[jj]-:hv jj;
        xmp:xv; xmp[ii]-:hv ii; xmp[jj]+:hv jj;
        xmm:xv; xmm[ii]-:hv ii; xmm[jj]-:hv jj;
        fpp:.opt._try_eval[fn;xpp];
        fpm:.opt._try_eval[fn;xpm];
        fmp:.opt._try_eval[fn;xmp];
        fmm:.opt._try_eval[fn;xmm];
        if[not all .dist._is_finite_scalar each (fpp;fpm;fmp;fmm); :()];
        val:.opt._hess_div[(fpp-fpm)-(fmp-fmm);4f;hv ii;hv jj];
        if[not .dist._is_finite_scalar val; :()];
        hm[ii;jj]:val; hm[jj;ii]:val;
        jj+:1];
      ii+:1];
    :hm];
  hm:hfn xv;
  ok_sh:(0h=type hm) and (nn=count hm) and all {(.la._is_num_vec x) and y=count x}[;nn] each hm;
  .opt.validate[ok_sh;"hessian must return an n x n numeric matrix"];
  if[.la._has_int_inf hm; :()];
  hf:"f"$hm;
  if[any {any (null x) or 0w=abs x} each hf; :()];
  hf
 };

/ Parse a single lower or upper bound endpoint; (::) or numeric null -> +-0w.
.opt._parse_bnd_val:{[v;is_lo]
  if[.opt._is_missing v; :$[is_lo;-0w;0w]];
  .opt.validate[(.opt._is_num_atom v) and not .la._has_int_inf v;"bound endpoint must be a numeric scalar, null, or (::)"];
  fv:`float$v;
  if[is_lo; .opt.validate[fv<>0w;"lower bound cannot be +0w"]];
  if[not is_lo; .opt.validate[fv<>-0w;"upper bound cannot be -0w"]];
  fv
 };

/ Parse lbfgs bounds option into (has_bounds; lo_vec; hi_vec).
.opt._parse_bounds:{[bnds;nn]
  if[bnds~(::); :(0b;nn#-0w;nn#0w)];
  is_atom_or_miss:{[v] (v~(::)) or .opt._is_num_atom v};
  is_single:((type bnds) in 5 6 7 8 9h) and 2=count bnds;
  if[(not is_single) and (0h=type bnds) and 2=count bnds;
    if[is_atom_or_miss[bnds 0] and is_atom_or_miss bnds 1; is_single:1b]];
  if[is_single;
    li:.opt._parse_bnd_val[bnds 0;1b];
    ui:.opt._parse_bnd_val[bnds 1;0b];
    .opt.validate[.opt._le[li;ui];"bounds must satisfy lower <= upper"];
    :(1b;nn#li;nn#ui)];
  .opt.validate[(0h=type bnds) and nn=count bnds;"bounds must be (::), a (lo;hi) pair, or a list of n (lo;hi) pairs"];
  lo:nn#-0w; hi:nn#0w;
  ii:0;
  while[ii<nn;
    pr:bnds ii;
    .opt.validate[(((type pr) in 0 5 6 7 8 9h) and 2=count pr);"each bound entry must be a (lo;hi) pair"];
    li:.opt._parse_bnd_val[pr 0;1b];
    ui:.opt._parse_bnd_val[pr 1;0b];
    .opt.validate[.opt._le[li;ui];"bounds must satisfy lower <= upper"];
    lo[ii]:li; hi[ii]:ui;
    ii+:1];
  (1b;lo;hi)
 };

/ Armijo backtracking line search with non-finite (0n/0w) trial rejection.
/ ctx: (fn; gfn; nn; eps_o). Returns (ok; alpha; xn; fn; gn).
.opt._armijo_ls:{[ctx;xv;fx;dv;gd;a1;avoid]
  fn:ctx 0; gfn:ctx 1; nn:ctx 2; eps_o:ctx 3;
  al:a1;
  kk:0;
  while[kk<60;
    xt:xv+al*dv;
    if[not any (null xt) or 0w=abs xt;
      if[(any 0f<>xt-xv) and $[count avoid;any 0f<>xt-avoid;1b];
        ft:.opt._try_eval[fn;xt];
        if[(.dist._is_finite_scalar ft) and .opt._le[ft;fx+1e-4*al*gd];
          gt:.opt._try_eval_g[fn;gfn;xt;nn;eps_o];
          if[0<count gt; :(1b;al;xt;ft;gt)]]]];
    al*:0.5;
    if[al<1e-18; :(0b;0f;xv;fx;`float$())];
    kk+:1];
  (0b;0f;xv;fx;`float$())
 };

/ Strong Wolfe zoom (Nocedal & Wright Alg 3.6) with non-finite rejection.
/ ctx: (fn; gfn; nn; eps_o; c2; cg); xvd: (xv; fx; dv; dg0)
.opt._wolfe_zoom:{[ctx;xvd;alo;ahi;flo]
  fn:ctx 0; gfn:ctx 1; nn:ctx 2; eps_o:ctx 3;
  xv:xvd 0; fx:xvd 1; dv:xvd 2; dg0:xvd 3;
  kk:0;
  while[(kk<25) or ctx[5] and (alo=0f) and ahi>1e-100;
    at:0.5*alo+ahi;
    if[(not ctx[5]) and .opt._le[abs ahi-alo;1e-14*1f|abs alo]; kk:25];
    if[(kk<25) or ctx[5];
      xt:xv+at*dv;
      ft:$[any (null xt) or 0w=abs xt;0n;.opt._try_eval[fn;xt]];
      $[(not .dist._is_finite_scalar ft) or (.opt._lt[fx+1e-4*at*dg0;ft]) or .opt._le[flo;ft];
        ahi:at;
        [gt:.opt._try_eval_g[fn;gfn;xt;nn;eps_o];
         $[0=count gt;
           ahi:at;
           [dgt:sum gt*dv;
            if[.opt._le[abs dgt;neg ctx[4]*dg0]; :(1b;at;xt;ft;gt)];
            if[.opt._le[0f;dgt*ahi-alo]; ahi:alo];
            alo:at; flo:ft]]]]];
    kk+:1];
  if[alo>0f;
    xt:xv+alo*dv;
    if[(any 0f<>xt-xv) and (.dist._is_finite_scalar flo) and .opt._le[flo;fx];
      gt:.opt._try_eval_g[fn;gfn;xt;nn;eps_o];
      if[0<count gt; :(1b;alo;xt;flo;gt)]]];
  (0b;0f;xv;fx;`float$())
 };

/ Approximate Wolfe fallback when f(x) hits float64 rounding floor near a nonzero optimum.
.opt._approx_wolfe_ls:{[ctx;xv;fx;dv;dg0;a1]
  fn:ctx 0; gfn:ctx 1; nn:ctx 2; eps_o:ctx 3;
  etol:1e-12*abs fx;
  if[etol<=0f; :(0b;0f;xv;fx;`float$())];
  al:a1;
  kk:0;
  while[kk<20;
    xt:xv+al*dv;
    if[(any 0f<>xt-xv) and not any (null xt) or 0w=abs xt;
      ft:.opt._try_eval[fn;xt];
      if[(.dist._is_finite_scalar ft) and .opt._le[ft;fx+etol];
        gt:.opt._try_eval_g[fn;gfn;xt;nn;eps_o];
        if[count gt;
          if[.opt._le[abs sum gt*dv;neg ctx[4]*dg0]; :(1b;al;xt;ft;gt)]]]];
    al*:0.5;
    kk+:1];
  (0b;0f;xv;fx;`float$())
 };

.opt._ls_fallback:{[ctx;xv;fx;dv;dg0;a1]
  ar:.opt._armijo_ls[ctx;xv;fx;dv;dg0;a1;()];
  $[ar 0;ar;.opt._approx_wolfe_ls[ctx;xv;fx;dv;dg0;a1]]
 };

/ Strong Wolfe line search (Nocedal & Wright Alg 3.5) with Armijo and approximate-Wolfe fallbacks.
.opt._wolfe_ls:{[ctx;xv;fx;dv;dg0;a1]
  if[not .dist._is_finite_scalar dg0; :(0b;0f;xv;fx;`float$())];
  fn:ctx 0; gfn:ctx 1; nn:ctx 2; eps_o:ctx 3;
  xvd:(xv;fx;dv;dg0);
  ap:0f; fp:fx;
  / CG has no inverse-Hessian scaling, so flat objectives need longer steps.
  ac:a1; amax:$[ctx[5];1e100;1e6]; hit_bad:0b;
  kk:0;
  while[(kk<25) or ctx[5] and (not hit_bad) and ap<ac;
    xt:xv+ac*dv;
    ft:$[any (null xt) or 0w=abs xt;0n;.opt._try_eval[fn;xt]];
    $[not .dist._is_finite_scalar ft;
      [amax:ac; hit_bad:1b;
       ac:0.5*ap+ac;
       if[.opt._le[ac-ap;1e-15*1f|ap]; kk:25]];
      [if[(.opt._lt[fx+1e-4*ac*dg0;ft]) or (kk>0) and .opt._le[fp;ft];
         zr:.opt._wolfe_zoom[ctx;xvd;ap;ac;fp];
         :$[zr 0;zr;.opt._ls_fallback[ctx;xv;fx;dv;dg0;a1]]];
       gt:.opt._try_eval_g[fn;gfn;xt;nn;eps_o];
       $[0=count gt;
         [amax:ac; hit_bad:1b;
          ac:0.5*ap+ac;
          if[.opt._le[ac-ap;1e-15*1f|ap]; kk:25]];
         [dgt:sum gt*dv;
          if[(any 0f<>xt-xv) and .opt._le[abs dgt;neg ctx[4]*dg0]; :(1b;ac;xt;ft;gt)];
          if[.opt._le[0f;dgt];
            zr:.opt._wolfe_zoom[ctx;xvd;ac;ap;ft];
            :$[zr 0;zr;.opt._ls_fallback[ctx;xv;fx;dv;dg0;a1]]];
          ap:ac; fp:ft;
          / Once a long CG expansion changes slope appreciably, interpolate its zero.
          grow:$[ctx[5] and (ac>1e6) and dgt>0.9*dg0;dg0%dg0-dgt;2f];
          ac:$[hit_bad;0.5*ap+amax;amax&grow*ac]]]]];
    kk+:1];
  .opt._ls_fallback[ctx;xv;fx;dv;dg0;a1]
 };

/ Damped Newton search direction: (H + ridge*I) d = -g via Cholesky, lstsq fallback if indefinite.
.opt._newton_dir:{[hm;gx;ridge;nn]
  hs:(0.5*hm)+0.5*flip hm;
  if[ridge>0f;
    ii:0;
    while[ii<nn; hs[ii;ii]+:ridge; ii+:1]];
  ll:@[.la.chol;hs;{()}];
  dv:$[0<count ll;
    .la.solve_tri[flip ll;.la.solve_tri_lower[ll;neg gx]];
    (.la.lstsq[hs;neg gx])`x];
  gd:$[any (null dv) or 0w=abs dv;0n;sum gx*dv];
  / A least-squares step can ignore the gradient in the Hessian null space.
  if[0=count ll;
    if[(max abs gx+hs mmu dv)>1e-8*max abs gx;
      :(0b;neg gx;neg sum gx*gx)]];
  if[(not .dist._is_finite_scalar gd) or not .opt._lt[gd;0f];
    :(0b;neg gx;neg sum gx*gx)];
  (1b;dv;gd)
 };

/ @desc Damped Newton-Raphson minimiser
/ @param f:fn — scalar objective callable
/ @param g:fn|(::) — gradient callable or (::) for .opt.grad
/ @param h:fn|(::) — Hessian callable or (::) for .opt.hess
/ @param x0:float[] — initial parameter vector
/ @param opts:dict — optional keys: maxiter (100), tol (1e-8), gtol (off), ridge_factor (1e-10), callback ((::))
/ @return dict — `x`fval`converged`iterations`message`gopt
.opt.newton:{[f;g;h;x0;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  if[not g~(::); .opt.validate[.opt._is_callable g;"g must be callable or (::)"]];
  if[not h~(::); .opt.validate[.opt._is_callable h;"h must be callable or (::)"]];
  xv:.opt._prep_x0 x0;
  nn:count xv;
  .opt._check_opts[opts;`maxiter`tol`gtol`ridge_factor`callback];
  maxit:.opt._opt_int_ge[opts;`maxiter;100;0];
  tol:.opt._opt_flt_gt[opts;`tol;1e-8;0f];
  use_gtol:`gtol in key opts;
  gtol:$[use_gtol;.opt._opt_flt_gt[opts;`gtol;0f;0f];0f];
  avoid:();
  ridge:.opt._fin_flt[.opt._get_opt[opts;`ridge_factor;1e-10];"ridge_factor"];
  .opt.validate[.opt._le[0f;ridge];"ridge_factor must be >= 0"];
  cb:.opt._opt_cb opts;
  ctx:(f;g;nn;0n);
  fx:.opt._try_eval[f;xv];
  if[not .dist._is_finite_scalar fx;
    :`x`fval`converged`iterations`message`gopt!(xv;fx;0b;0;"non-finite initial function value";nn#0n)];
  gx:.opt._try_eval_g[f;g;xv;nn;0n];
  if[0=count gx;
    :`x`fval`converged`iterations`message`gopt!(xv;fx;0b;0;"non-finite initial gradient";nn#0n)];
  if[.opt._le[max abs gx;gtol];
    :`x`fval`converged`iterations`message`gopt!(xv;fx;1b;0;"converged";gx)];
  it:0;
  while[it<maxit;
    hm:.opt._try_eval_h[f;h;xv;nn];
    if[0=count hm;
      :`x`fval`converged`iterations`message`gopt!(xv;fx;0b;it;"non-finite Hessian";gx)];
    dr:.opt._newton_dir[hm;gx;ridge;nn];
    is_nw:dr 0; dv:dr 1; gd:dr 2;
    ls:();
    small:.opt._le[max abs dv;tol];
    if[is_nw and (use_gtol or small);
      xn:xv+dv;
      fn:$[use_gtol and any (null xn) or 0w=abs xn;0n;.opt._try_eval[f;xn]];
      if[(.dist._is_finite_scalar fn) and $[use_gtol;
          .opt._le[fn-fx;2f*.opt._EPS*abs fx];
          .opt._le[fn;fx+.opt._EPS*abs fx]];
        gn:.opt._try_eval_g[f;g;xn;nn;0n];
        if[(0<count gn) and ((not use_gtol) or .opt._lt[max abs gn;max abs gx]);
          ls:(1b;1f;xn;fn;gn)]]];
    if[0=count ls;
      ls:.opt._armijo_ls[ctx;xv;fx;dv;gd;1f;avoid];
      if[(not ls 0) and is_nw;
        ls:.opt._armijo_ls[ctx;xv;fx;neg gx;neg sum gx*gx;1f%1f|.la._norm2 gx;avoid]];
      if[not ls 0;
        :`x`fval`converged`iterations`message`gopt!(xv;fx;0b;it;"line search failed to find descent step";gx)];
      small:(.opt._le[1e-4;ls 1]) and .opt._le[max abs (ls 2)-xv;tol]];
    / Armijo would accept the reverse of a rounded increase as descent.
    avoid:$[use_gtol and .opt._lt[fx;ls 3];xv;()];
    xv:ls 2; fx:ls 3; gx:ls 4;
    it+:1;
    if[not cb~(::); cb xv];
    done:(.opt._le[max abs gx;gtol]) or (not use_gtol) and small;
    if[(it<maxit) and done;
      :`x`fval`converged`iterations`message`gopt!(xv;fx;1b;it;"converged";gx)]];
  `x`fval`converged`iterations`message`gopt!(xv;fx;0b;maxit;"maximum iterations reached";gx)
 };

/ Compare the angle to avoid discarding small, well-aligned curvature pairs.
.opt._curvature_rho:{[sv_;yv]
  sy:sum sv_*yv;
  if[not .opt._lt[1e-14*(.la._norm2 sv_)*.la._norm2 yv;sy]; :0n];
  rho:1f%sy;
  $[(rho>0f) and .dist._is_finite_scalar rho;rho;0n]
 };

.opt._bfgs_update:{[hinv;sv_;yv]
  rho:.opt._curvature_rho[sv_;yv];
  if[null rho; :hinv];
  hy:hinv mmu yv;
  yhy:sum yv*hy;
  cc:(1f+rho*yhy)*rho;
  hn:(hinv+cc*sv_*\:sv_)-rho*(sv_*\:hy)+hy*\:sv_;
  if[any {any (null x) or 0w=abs x} each hn; :hinv];
  (0.5*hn)+0.5*flip hn
 };

/ @desc BFGS quasi-Newton minimiser with Strong Wolfe / Armijo line search
/ @param f:fn — scalar objective callable
/ @param g:fn|(::) — gradient callable or (::) for finite-difference gradient
/ @param x0:float[] — initial parameter vector
/ @param opts:dict — optional keys: maxiter (200), gtol (1e-5), epsilon (auto), callback ((::))
/ @return dict — `x`fval`converged`iterations`message`gopt`Hinv
.opt.bfgs:{[f;g;x0;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  if[not g~(::); .opt.validate[.opt._is_callable g;"g must be callable or (::)"]];
  xv:.opt._prep_x0 x0;
  nn:count xv;
  .opt._check_opts[opts;`maxiter`gtol`epsilon`callback];
  maxit:.opt._opt_int_ge[opts;`maxiter;200;0];
  gtol:.opt._opt_flt_gt[opts;`gtol;1e-5;0f];
  eps_o:.opt._get_opt[opts;`epsilon;0n];
  if[not .opt._is_missing eps_o; .opt._get_eps[xv;0b;3f;eps_o]];
  cb:.opt._opt_cb opts;
  ctx:(f;g;nn;eps_o;0.9;0b);
  hinv:.la.eye nn;
  fx:.opt._try_eval[f;xv];
  if[not .dist._is_finite_scalar fx;
    :`x`fval`converged`iterations`message`gopt`Hinv!(xv;fx;0b;0;"non-finite initial function value";nn#0n;hinv)];
  gx:.opt._try_eval_g[f;g;xv;nn;eps_o];
  if[0=count gx;
    :`x`fval`converged`iterations`message`gopt`Hinv!(xv;fx;0b;0;"non-finite initial gradient";nn#0n;hinv)];
  if[.opt._le[max abs gx;gtol];
    :`x`fval`converged`iterations`message`gopt`Hinv!(xv;fx;1b;0;"converged";gx;hinv)];
  prev_fx:fx;
  it:0;
  while[it<maxit;
    dv:neg hinv mmu gx;
    gd:sum gx*dv;
    reset:0b;
    if[(not .dist._is_finite_scalar gd) or not .opt._lt[gd;0f];
      hinv:.la.eye nn; dv:neg gx; gd:neg sum gx*gx; reset:1b];
    / SciPy seeds Wolfe from the last decrease, initially half the gradient norm.
    a1:$[(it=0) or reset;1f&1.01%.la._norm2 gx;1f&2.02*(fx-prev_fx)%gd];
    if[not a1>0f; a1:1f];
    ls:.opt._wolfe_ls[ctx;xv;fx;dv;gd;a1];
    if[(not ls 0) and not reset;
      hinv:.la.eye nn; dv:neg gx; gd:neg sum gx*gx;
      ls:.opt._wolfe_ls[ctx;xv;fx;dv;gd;1f%1f|.la._norm2 gx]];
    if[not ls 0;
      :`x`fval`converged`iterations`message`gopt`Hinv!(xv;fx;0b;it;"line search failed to converge";gx;hinv)];
    hinv:.opt._bfgs_update[hinv;(ls 2)-xv;(ls 4)-gx];
    prev_fx:fx;
    xv:ls 2; fx:ls 3; gx:ls 4;
    it+:1;
    if[not cb~(::); cb xv];
    if[(it<maxit) and .opt._le[max abs gx;gtol];
      :`x`fval`converged`iterations`message`gopt`Hinv!(xv;fx;1b;it;"converged";gx;hinv)]];
  `x`fval`converged`iterations`message`gopt`Hinv!(xv;fx;0b;maxit;"maximum iterations reached";gx;hinv)
 };

/ Two-loop L-BFGS recursion on history lists (s_his; y_his; r_his).
.opt._lbfgs_two_loop:{[gx;s_his;y_his;r_his]
  kk:count s_his;
  if[kk=0; :neg gx];
  qv:gx;
  alv:kk#0f;
  ii:kk-1;
  while[ii>=0;
    ai:(r_his ii)*sum (s_his ii)*qv;
    alv[ii]:ai;
    qv-:ai*y_his ii;
    ii-:1];
  sl:last s_his; yl:last y_his;
  yy:sum yl*yl;
  gam:$[yy>0f;(sum sl*yl)%yy;1f];
  rv:gam*qv;
  ii:0;
  while[ii<kk;
    bi:(r_his ii)*sum (y_his ii)*rv;
    rv+:(s_his ii)*(alv ii)-bi;
    ii+:1];
  neg rv
 };

/ Projected L-BFGS direction on free variables for box-constrained problems.
.opt._lbfgs_proj_dir:{[xv;gx;lo;hi;s_his;y_his]
  act_lo:(.opt._le'[xv;lo]) and .opt._lt'[0f;gx];
  act_hi:(.opt._le'[hi;xv]) and .opt._lt'[gx;0f];
  pinned:.opt._eq'[lo;hi];
  free:not act_lo or act_hi or pinned;
  if[not any free; :(0b;(count xv)#0f)];
  mask:"f"$free;
  sf_l:(); yf_l:(); r_l:();
  ii:0; kk:count s_his;
  while[ii<kk;
    sf:(s_his ii)*mask;
    yf:(y_his ii)*mask;
    rho:.opt._curvature_rho[sf;yf];
    if[not null rho;
      sf_l,:enlist sf; yf_l,:enlist yf; r_l,:rho];
    ii+:1];
  dv:(.opt._lbfgs_two_loop[gx*mask;sf_l;yf_l;r_l])*mask;
  / Keep boundary-free variables moving into the feasible box
  bad:((.opt._le'[xv;lo]) and .opt._lt'[dv;0f]) or (.opt._le'[hi;xv]) and .opt._lt'[0f;dv];
  if[any bad; dv:@[dv;where bad;:;(neg gx) where bad]];
  gd:sum gx*dv;
  if[(not .dist._is_finite_scalar gd) or not .opt._lt[gd;0f];
    :(0b;neg gx*mask)];
  (0<count sf_l;dv)
 };

/ Projected Armijo backtracking line search along x(al) = clip(x + al * d, lo, hi).
/ ctx: (fn; gfn; nn; eps_o); bnds: (lo; hi)
.opt._lbfgs_proj_ls:{[ctx;xv;fx;gx;dv;bnds;a1]
  fn:ctx 0; gfn:ctx 1; nn:ctx 2;
  lo:bnds 0; hi:bnds 1;
  al:a1;
  kk:0;
  while[kk<60;
    xt:lo|hi&xv+al*dv;
    st:xt-xv;
    gs:sum gx*st;
    if[not .opt._lt[gs;0f]; :(0b;0f;xv;fx;`float$())];
    ft:.opt._try_eval[fn;xt];
    if[(.dist._is_finite_scalar ft) and .opt._le[ft;fx+1e-4*gs];
      gt:$[gfn~(::);.opt._try_fd_g[fn;xt;nn;0n;bnds];.opt._try_eval_g[fn;gfn;xt;nn;0n]];
      if[0<count gt; :(1b;al;xt;ft;gt)]];
    al*:0.5;
    if[al<1e-18; :(0b;0f;xv;fx;`float$())];
    kk+:1];
  (0b;0f;xv;fx;`float$())
 };

/ Append (s, y) curvature pair to bounded rolling L-BFGS history.
.opt._lbfgs_push:{[hist;sv_;yv;mm]
  s_his:hist 0; y_his:hist 1; r_his:hist 2;
  rho:.opt._curvature_rho[sv_;yv];
  if[null rho; :hist];
  s_his,:enlist sv_; y_his,:enlist yv; r_his,:rho;
  if[mm<count s_his; s_his:1_s_his; y_his:1_y_his; r_his:1_r_his];
  (s_his;y_his;r_his)
 };

/ Execute one L-BFGS step (bounded or unconstrained), returning (ls; updated_hist).
.opt._lbfgs_step:{[ctx;xv;fx;gx;bp;hist]
  if[bp 0;
    bnds:(bp 1;bp 2);
    pd:.opt._lbfgs_proj_dir[xv;gx;bp 1;bp 2;hist 0;hist 1];
    a1:$[pd 0;1f;1f%1f|.la._norm2 pd 1];
    r1:.opt._lbfgs_proj_ls[ctx;xv;fx;gx;pd 1;bnds;a1];
    if[(not r1 0) and pd 0;
      hist:(();();());
      pd:.opt._lbfgs_proj_dir[xv;gx;bp 1;bp 2;();()];
      r1:.opt._lbfgs_proj_ls[ctx;xv;fx;gx;pd 1;bnds;1f%1f|.la._norm2 pd 1]];
    :(r1;hist)];
  dv:.opt._lbfgs_two_loop[gx;hist 0;hist 1;hist 2];
  gd:sum gx*dv;
  used_h:0<count hist 0;
  if[(not .dist._is_finite_scalar gd) or not .opt._lt[gd;0f];
    hist:(();();()); dv:neg gx; gd:neg sum gx*gx; used_h:0b];
  a1:$[used_h;1f;1f%1f|.la._norm2 gx];
  r1:.opt._wolfe_ls[ctx;xv;fx;dv;gd;a1];
  if[(not r1 0) and used_h;
    hist:(();();());
    r1:.opt._wolfe_ls[ctx;xv;fx;neg gx;neg sum gx*gx;1f%1f|.la._norm2 gx]];
  (r1;hist)
 };

/ @desc Limited-memory BFGS minimiser with optional box bounds
/ @param f:fn — scalar objective callable
/ @param g:fn|(::) — gradient callable or (::) for finite-difference gradient
/ @param x0:float[] — initial parameter vector
/ @param opts:dict — optional keys: maxiter (200), m (10), pgtol (1e-5), factr (1e7), bounds ((::)), callback ((::))
/ @return dict — `x`fval`converged`iterations`message`gopt
.opt.lbfgs:{[f;g;x0;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  if[not g~(::); .opt.validate[.opt._is_callable g;"g must be callable or (::)"]];
  xv:.opt._prep_x0 x0;
  nn:count xv;
  .opt._check_opts[opts;`maxiter`m`pgtol`factr`bounds`callback];
  maxit:.opt._opt_int_ge[opts;`maxiter;200;0];
  mm:.opt._opt_int_ge[opts;`m;10;1];
  pgtol:.opt._opt_flt_gt[opts;`pgtol;1e-5;0f];
  factr:.opt._fin_flt[.opt._get_opt[opts;`factr;1e7];"factr"];
  .opt.validate[.opt._le[0f;factr];"factr must be >= 0"];
  bp:.opt._parse_bounds[.opt._get_opt[opts;`bounds;(::)];nn];
  cb:.opt._opt_cb opts;
  ctx:(f;g;nn;0n;0.9;0b);
  if[bp 0; xv:(bp 1)|(bp 2)&xv];
  fx:.opt._try_eval[f;xv];
  if[not .dist._is_finite_scalar fx;
    :`x`fval`converged`iterations`message`gopt!(xv;fx;0b;0;"non-finite initial function value";nn#0n)];
  gx:$[(bp 0) and g~(::);.opt._try_fd_g[f;xv;nn;0n;1_bp];.opt._try_eval_g[f;g;xv;nn;0n]];
  if[0=count gx;
    :`x`fval`converged`iterations`message`gopt!(xv;fx;0b;0;"non-finite initial gradient";nn#0n)];
  pgn:$[bp 0;max abs (xv-bp 2)|gx&xv-bp 1;max abs gx];
  if[.opt._le[pgn;pgtol];
    :`x`fval`converged`iterations`message`gopt!(xv;fx;1b;0;"converged";gx)];
  hist:(();();());
  ftol:factr*.opt._EPS;
  it:0;
  while[it<maxit;
    sr:.opt._lbfgs_step[ctx;xv;fx;gx;bp;hist];
    ls:sr 0; hist:sr 1;
    if[not ls 0;
      :`x`fval`converged`iterations`message`gopt!(xv;fx;0b;it;"line search failed to converge";gx)];
    hist:.opt._lbfgs_push[hist;(ls 2)-xv;(ls 4)-gx;mm];
    df:fx-ls 3;
    fsc:1f|(abs fx)|abs ls 3;
    xv:ls 2; fx:ls 3; gx:ls 4;
    it+:1;
    if[not cb~(::); cb xv];
    pgn:$[bp 0;max abs (xv-bp 2)|gx&xv-bp 1;max abs gx];
    if[(it<maxit) and (.opt._le[pgn;pgtol]) or (factr>0f) and (df>=0f) and .opt._le[df;ftol*fsc];
      :`x`fval`converged`iterations`message`gopt!(xv;fx;1b;it;"converged";gx)]];
  `x`fval`converged`iterations`message`gopt!(xv;fx;0b;maxit;"maximum iterations reached";gx)
 };

/ Nelder-Mead safe scalar evaluation: maps non-finite numeric values to +0w so iasc ranks them last.
.opt._nm_eval:{[fn;xv]
  if[any (null xv) or 0w=abs xv; :0w];
  y:.opt._try_eval[fn;xv];
  $[.dist._is_finite_scalar y;y;0w]
 };

/ @desc Nelder-Mead simplex minimiser (matching scipy.optimize.fmin coefficients and stopping rule)
/ @param f:fn — scalar objective callable
/ @param x0:float[] — initial parameter vector
/ @param opts:dict — optional keys: maxiter (500), xtol (1e-4), ftol (1e-4), callback ((::))
/ @return dict — `x`fval`converged`iterations`message
.opt.nm:{[f;x0;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  xv:.opt._prep_x0 x0;
  nn:count xv;
  .opt._check_opts[opts;`maxiter`xtol`ftol`callback];
  maxit:.opt._opt_int_ge[opts;`maxiter;500;0];
  xtol:.opt._opt_flt_gt[opts;`xtol;1e-4;0f];
  ftol:.opt._opt_flt_gt[opts;`ftol;1e-4;0f];
  cb:.opt._opt_cb opts;
  f0:.opt._try_eval[f;xv];
  if[not .dist._is_finite_scalar f0;
    :`x`fval`converged`iterations`message!(xv;f0;0b;0;"non-finite initial function value")];
  sim:enlist xv;
  ii:0;
  while[ii<nn;
    vv:xv;
    vv[ii]:$[vv[ii]<>0f;1.05*vv ii;0.00025];
    sim,:enlist vv;
    ii+:1];
  fsim:f0,.opt._nm_eval[f;] each 1_sim;
  ord:iasc fsim; sim:sim ord; fsim:fsim ord;
  / fmin counts the initial simplex and calls back on the final tolerance check.
  it:1&maxit;
  while[it<maxit;
    if[(all 0w>abs fsim) and (.opt._le[max raze abs (1_sim)-\:first sim;xtol]) and .opt._le[max abs (1_fsim)-first fsim;ftol];
      if[not cb~(::); cb first sim];
      :`x`fval`converged`iterations`message!(first sim;first fsim;1b;it;"converged")];
    xcen:(sum neg[1]_sim)%"f"$nn;
    xw:sim nn;
    xr:(2f*xcen)-xw;
    fxr:.opt._nm_eval[f;xr];
    shrink:0b;
    $[.opt._lt[fxr;first fsim];
      [xt:(3f*xcen)-2f*xw;
       ft:.opt._nm_eval[f;xt];
       $[.opt._lt[ft;fxr];[sim[nn]:xt; fsim[nn]:ft];[sim[nn]:xr; fsim[nn]:fxr]]];
      .opt._lt[fxr;fsim nn-1];
      [sim[nn]:xr; fsim[nn]:fxr];
      $[.opt._lt[fxr;fsim nn];
        [xt:(1.5*xcen)-0.5*xw;
         ft:.opt._nm_eval[f;xt];
         $[.opt._le[ft;fxr];[sim[nn]:xt; fsim[nn]:ft];shrink:1b]];
        [xt:(0.5*xcen)+0.5*xw;
         ft:.opt._nm_eval[f;xt];
         $[.opt._lt[ft;fsim nn];[sim[nn]:xt; fsim[nn]:ft];shrink:1b]]]];
    if[shrink;
      jj:1;
      while[jj<=nn;
        sim[jj]:(first sim)+0.5*(sim jj)-first sim;
        fsim[jj]:.opt._nm_eval[f;sim jj];
        jj+:1]];
    ord:iasc fsim; sim:sim ord; fsim:fsim ord;
    it+:1;
    if[not cb~(::); cb first sim]];
  `x`fval`converged`iterations`message!(first sim;first fsim;0b;it;"maximum iterations reached")
 };

/=============================================================================
/ 5. Secondary multivariate optimisers
/=============================================================================

.opt._result:{[xv;fx;it;ok;msg]
  `x`fval`converged`iterations`message!(xv;fx;ok;it;msg)
 };

/ Leave room for a distinct midpoint when the line search bisects the step.
.opt._probe_step:{[xv;dv]
  a:1f;
  while[not any 0f<>(xv+0.5*a*dv)-xv;
    if[a>=1e100;:0n];
    a:1e100&2f*a];
  a
 };

.opt._pr_dir:{[dv;gx;gn]
  beta:(sum gn*gn-gx)%sum gx*gx;
  if[not beta>0f;:neg gn];
  dir:(beta*dv)-gn;
  $[.opt._lt[sum gn*dir;0f];dir;neg gn]
 };

/ Bound the largest relative perturbation along v, ignoring inactive coordinates.
.opt._hess_vec:{[ctx;xv;gx;v]
  eps:(sqrt .opt._EPS)%max (abs v)%1f|abs xv;
  gp:.opt._try_eval_g[ctx 0;ctx 1;xv+eps*v;ctx 2;0n];
  $[count gp;(gp-gx)%eps;()]
 };

.opt._ncg_dir:{[ctx;h;xv;gx]
  nn:count xv;
  hm:$[h~(::);();.opt._try_eval_h[ctx 0;h;xv;nn]];
  if[(not h~(::)) and 0=count hm;:()];
  / Rescale both sides of the Newton system before residual dot products underflow.
  scale:max abs gx;
  if[scale within 1e-100 1e100;scale:1f];
  p:nn#0f; r:neg gx%scale; v:r;
  mag:sum abs r;
  stop:mag*0.5&sqrt mag*scale;
  rr:sum r*r;
  ii:0;
  while[(ii<20*nn) and (sum abs r)>stop;
    hv:$[count hm;hm mmu v;.opt._hess_vec[ctx;xv;gx;v]];
    if[scale<>1f;hv%:scale];
    if[not .opt._is_fin_vec hv;:()];
    curv:sum v*hv;
    / Negative curvature truncates the solve. The first step still needs descent.
    if[curv<=0f;:$[ii=0;neg gx;p]];
    alpha:rr%curv;
    p+:alpha*v;
    r-:alpha*hv;
    rn:sum r*r;
    v:r+(rn%rr)*v;
    rr:rn;
    ii+:1];
  p
 };

.opt._cg_run:{[f;g;h;x0;opts;newton]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  if[not g~(::);.opt.validate[.opt._is_callable g;"g must be callable or (::)"]];
  if[not h~(::);.opt.validate[.opt._is_callable h;"h must be callable or (::)"]];
  xv:.opt._prep_x0 x0;
  nn:count xv;
  tk:$[newton;`avextol;`gtol];
  .opt._check_opts[opts;`maxiter`callback,tk];
  maxit:.opt._opt_int_ge[opts;`maxiter;200;0];
  tol:.opt._opt_flt_gt[opts;tk;1e-5;0f];
  cb:.opt._opt_cb opts;
  ctx:(f;g;nn;0n;$[newton;0.9;0.4];not newton);
  fx:.opt._try_eval[f;xv];
  if[not .dist._is_finite_scalar fx;:.opt._result[xv;fx;0;0b;"non-finite initial function value"]];
  gx:.opt._try_eval_g[f;g;xv;nn;0n];
  if[0=count gx;:.opt._result[xv;fx;0;0b;"non-finite initial gradient"]];
  if[(max abs gx)<=$[newton;0f;tol];:.opt._result[xv;fx;0;1b;"converged"]];
  dv:neg gx;
  it:0;
  while[it<maxit;
    if[newton;
      dv:.opt._ncg_dir[ctx;h;xv;gx];
      if[0=count dv;:.opt._result[xv;fx;it;0b;"non-finite Hessian product"]]];
    / Scale only the search step so the PR recurrence keeps the original direction.
    dir:$[newton;dv;dv%1f|.la._norm2 dv];
    a1:$[newton;1f;.opt._probe_step[xv;dir]];
    ls:$[null a1;enlist 0b;.opt._wolfe_ls[ctx;xv;fx;dir;sum gx*dir;a1]];
    if[not ls 0;:.opt._result[xv;fx;it;0b;"line search failed to converge"]];
    step:sum abs (ls 2)-xv;
    if[not newton;dv:.opt._pr_dir[dv;gx;ls 4]];
    xv:ls 2; fx:ls 3; gx:ls 4;
    it+:1;
    if[not cb~(::);cb xv];
    done:$[newton;(step<=nn*tol) or 0f=max abs gx;(max abs gx)<=tol];
    if[done and it<maxit;:.opt._result[xv;fx;it;1b;"converged"]]];
  .opt._result[xv;fx;it;0b;"maximum iterations reached"]
 };

.opt.cg:{[f;g;x0;opts] .opt._cg_run[f;g;(::);x0;opts;0b]};
.opt.ncg:{[f;g;h;x0;opts] .opt._cg_run[f;g;h;x0;opts;1b]};

.opt._powell_eval:{[f;xv;dv;a] .opt._nm_eval[f;xv+a*dv]};

.opt._powell_line:{[f;xv;fx;dv;xtol]
  phi:.opt._powell_eval[f;xv;dv;];
  a:0f; b:.opt._probe_step[xv;dv];
  if[null b;:()];
  fb:phi b; back:phi neg b;
  / Two infeasible probes can hide a narrow interval around the incumbent.
  while[(b>xtol) and (fb=0w) and back=0w;
    b*:0.5;fb:phi b;back:phi neg b];
  if[.opt._lt[back;fb];b:neg b;fb:back];
  $[.opt._lt[fb;fx];
    [c:2f*b;fc:phi c;
     while[.opt._lt[fc;fb];
       if[(abs c)>=1e100;:()];
       a:b;b:c;fb:fc;c*:2f;fc:phi c]];
    [c:abs b;a:neg c;b:0f;fb:fx]];
  / min1 stops on non-finite values, so give invalid probes a finite penalty.
  bounded:{[fn;t] 1.7976931348623157e308&fn t}[phi;];
  r:.opt.min1[bounded;a&c;a|c;enlist[`xatol]!enlist xtol];
  if[not r`converged;:()];
  if[.opt._lt[r`fval;fb];b:r`x;fb:r`fval];
  (xv+b*dv;fb)
 };

/ Powell replaces the direction of greatest decrease only if extrapolation
/ predicts an improvement beyond the current sweep.
.opt._powell_extend:{[start;fx;trial;delta]
  if[not .opt._lt[trial;start];:0b];
  gap:(start-fx)-delta;
  diff:start-trial;
  (2f*((start-fx)+trial-fx)*gap*gap)<delta*diff*diff
 };

.opt.powell:{[f;x0;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  xv:.opt._prep_x0 x0;
  .opt._check_opts[opts;`maxiter`xtol`ftol`callback];
  maxit:.opt._opt_int_ge[opts;`maxiter;200;0];
  xtol:.opt._opt_flt_gt[opts;`xtol;1e-4;0f];
  ftol:.opt._opt_flt_gt[opts;`ftol;1e-4;0f];
  cb:.opt._opt_cb opts;
  fx:.opt._try_eval[f;xv];
  if[not .dist._is_finite_scalar fx;:.opt._result[xv;fx;0;0b;"non-finite initial function value"]];
  dirs:.la.eye count xv;
  it:0;
  while[it<maxit;
    start:fx; old:xv; delta:0f; idx:0; ii:0;
    while[ii<count dirs;
      r:.opt._powell_line[f;xv;fx;dirs ii;xtol];
      if[0=count r;:.opt._result[xv;fx;it;0b;"line search failed to converge"]];
      if[delta<fx-r 1;delta:fx-r 1;idx:ii];
      xv:r 0;fx:r 1;ii+:1];
    it+:1;
    if[not cb~(::);cb xv];
    if[it=maxit;:.opt._result[xv;fx;it;0b;"maximum iterations reached"]];
    if[(2f*start-fx)<=1e-20+ftol*(abs start)+abs fx;
      :.opt._result[xv;fx;it;1b;"converged"]];
    dv:xv-old;
    if[.opt._powell_extend[start;fx;.opt._nm_eval[f;xv+dv];delta];
      r:.opt._powell_line[f;xv;fx;dv;xtol];
      if[0=count r;:.opt._result[xv;fx;it;0b;"line search failed to converge"]];
      if[.opt._lt[r 1;fx];
        dirs[idx]:last dirs;dirs[-1+count dirs]:(r 0)-xv;
        xv:r 0;fx:r 1]]];
  .opt._result[xv;fx;it;0b;"maximum iterations reached"]
 };

.opt._basin:{[f;g;x0;opts]
  .opt._check_opts[opts;`method`T`stepsize`niter`callback];
  meth:.opt._get_opt[opts;`method;`bfgs];
  .opt.validate[$[-11h=type meth;meth in `bfgs`nm;0b];"unknown local method"];
  niter:.opt._opt_int_ge[opts;`niter;100;0];
  step:.opt._opt_flt_gt[opts;`stepsize;0.5;0f];
  temp:.opt._fin_flt[.opt._get_opt[opts;`T;1f];"T"];
  .opt.validate[temp>=0f;"T must be >= 0"];
  cb:.opt._opt_cb opts;
  local:$[meth=`nm;.opt.nm[f;;()!()];.opt.bfgs[f;g;;()!()]];
  cur:local x0;
  if[not cur`converged;:.opt._result[cur`x;cur`fval;0;0b;cur`message]];
  best:cur;
  it:0;
  while[it<niter;
    trial:cur[`x]+step*((count x0)?2f)-1f;
    if[.opt._is_fin_vec trial;
      cand:local trial;
      if[cand`converged;
        diff:cand[`fval]-cur`fval;
        if[$[diff<=0f;1b;temp=0f;0b;(first 1?1f)<exp neg diff%temp];cur:cand];
        if[.opt._lt[cur`fval;best`fval];best:cur]]];
    it+:1;
    if[not cb~(::);cb cur`x]];
  .opt._result[best`x;best`fval;it;1b;"converged"]
 };

.opt.basinhopping:{[f;x0;opts] .opt._basin[f;(::);x0;opts]};

/ @desc Multivariate optimiser dispatcher (statsmodels.base.optimizer.Optimizer._fit parity)
/ @param f:fn — scalar objective callable
/ @param x0:float[] — initial parameter vector
/ @param opts:dict — method (`bfgs), score ((::)), hess ((::)), plus method-specific keys
/ @return dict — optimiser result dictionary from selected method
.opt.fit:{[f;x0;opts]
  .opt.validate[.opt._is_callable f;"f must be callable"];
  .opt._prep_x0 x0;
  ks:.opt._opt_keys opts;
  meth:.opt._get_opt[opts;`method;`bfgs];
  methods:`bfgs`lbfgs`nm`powell`cg`ncg;
  .opt.validate[$[-11h=type meth;meth in methods,`newton`basinhopping`minimize;0b];"unknown method"];
  sc:.opt._get_opt[opts;`score;(::)];
  if[not sc~(::); .opt.validate[.opt._is_callable sc;"score must be callable or (::)"]];
  hs:.opt._get_opt[opts;`hess;(::)];
  if[not hs~(::); .opt.validate[.opt._is_callable hs;"hess must be callable or (::)"]];
  rks:ks except `method`score`hess;
  if[meth=`minimize;
    meth:.opt._get_opt[opts;`min_method;`bfgs];
    .opt.validate[$[-11h=type meth;meth in methods;0b];"unknown min_method"];
    rks:rks except enlist `min_method];
  sub:$[0=count rks;()!();rks!opts rks];
  $[meth=`newton; .opt.newton[f;sc;hs;x0;sub];
    meth=`bfgs;   .opt.bfgs[f;sc;x0;sub];
    meth=`lbfgs;  .opt.lbfgs[f;sc;x0;sub];
    meth=`nm;     .opt.nm[f;x0;sub];
    meth=`cg;     .opt.cg[f;sc;x0;sub];
    meth=`ncg;    .opt.ncg[f;sc;hs;x0;sub];
    meth=`powell; .opt.powell[f;x0;sub];
                  .opt._basin[f;sc;x0;sub]]
 };
