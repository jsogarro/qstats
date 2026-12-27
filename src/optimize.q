/ optimize.q — Numerical Differentiation, 1D Root-Finding & Minimisation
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
.opt._check_opts:{[opts;allowed]
  .opt.validate[$[99h=type opts;(98h<>type key opts) and 98h<>type value opts;0b];"opts must be a dictionary"];
  ks:key opts;
  .opt.validate[$[0=count ks;(type ks) in 0 11h;11h=type ks];"opts keys must be symbols"];
  if[0<count ks;
    .opt.validate[(count ks)=count distinct ks;"duplicate option key(s)"];
    .opt.validate[all ks in allowed;"unknown option(s)"]];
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
