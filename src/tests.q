/=============================================================================
/ tests.q — Parametric hypothesis tests
/ Namespace: .htest (not .test, to avoid collision with the test framework)
/ Wave 4 of qstats master plan.
/ Every test returns a dictionary with these keys:
/   statistic   — test statistic
/   df          — degrees of freedom (atom, pair, or null)
/   p_value     — p-value for the requested alternative
/   method      — string description
/   alternative — "two.sided" | "less" | "greater"
/   ci          — 2-element list (lo, hi); 0n for a bound not computed
/=============================================================================

.htest.validate:{[check;msg]
  if[not check;'`$"invalid_arg: ",msg];
 };

/ alt must be the symbol two.sided, less or greater. Short-circuits on type:
/ `and` evaluates both sides, and `in` on a string is a vector.
.htest.validate_alt:{[alt]
  .htest.validate[$[-11h=type alt;alt in `two.sided`less`greater;0b];"alternative must be one of two.sided, less, greater"];
 };

/=============================================================================
/ 1. t-Tests
/=============================================================================

/ t-based p-value and 95% CI for the requested alternative. A one-sided CI
/ has an infinite bound (0w / -0w).
.htest._tp:{[alt;tstat;df]
  $[alt=`greater;.dist.pt[neg tstat;df];alt=`less;.dist.pt[tstat;df];2f*.dist.pt[neg abs tstat;df]]
 };
.htest._tci:{[alt;df;est;se]
  $[alt=`greater;(est-.dist.qt[0.95;df]*se;0w);
    alt=`less;(-0w;est+.dist.qt[0.95;df]*se);
    [tcrit:.dist.qt[0.975;df];est+(neg tcrit*se;tcrit*se)]]
 };

/ One-sample t-test: t = (mx - mu0) / (s / sqrt(n)), df = n - 1.
.htest.ttest1_alt:{[x;mu0;alt]
  n:count x;
  .htest.validate[n>1;"ttest1 requires at least 2 observations"];
  .htest.validate_alt alt;
  mx:avg x;
  s:.desc.sd x;
  se:s%sqrt n;
  tstat:(mx-mu0)%se;
  df:n-1;
  `statistic`df`p_value`method`alternative`ci!(tstat;df;.htest._tp[alt;tstat;df];"One Sample t-test";string alt;.htest._tci[alt;df;mx;se])
 };
.htest.ttest1:{[x;mu0] .htest.ttest1_alt[x;mu0;`two.sided]};

/ Two-sample t-test, equal variance (pooled SD), df = nx + ny - 2.
.htest.ttest2_alt:{[x;y;alt]
  nx:count x;
  ny:count y;
  .htest.validate[(nx>1) and ny>1;"ttest2 requires at least 2 observations per group"];
  .htest.validate_alt alt;
  mx:avg x;
  my:avg y;
  vx:.desc.var x;
  vy:.desc.var y;
  sp:sqrt (((nx-1)*vx)+(ny-1)*vy)%nx+ny-2;
  se:sp*sqrt (1f%nx)+1f%ny;
  tstat:(mx-my)%se;
  df:nx+ny-2;
  `statistic`df`p_value`method`alternative`ci!(tstat;df;.htest._tp[alt;tstat;df];"Two Sample t-test (equal variance)";string alt;.htest._tci[alt;df;mx-my;se])
 };
.htest.ttest2:{[x;y] .htest.ttest2_alt[x;y;`two.sided]};

/ Welch's t-test (unequal variance), Welch-Satterthwaite df.
.htest.welch_alt:{[x;y;alt]
  nx:count x;
  ny:count y;
  .htest.validate[(nx>1) and ny>1;"welch requires at least 2 observations per group"];
  .htest.validate_alt alt;
  mx:avg x;
  my:avg y;
  vx:.desc.var x;
  vy:.desc.var y;
  vx_n:vx%nx;
  vy_n:vy%ny;
  se:sqrt vx_n+vy_n;
  tstat:(mx-my)%se;
  num:(vx_n+vy_n) xexp 2;
  den:((vx_n xexp 2)%nx-1)+(vy_n xexp 2)%ny-1;
  df:num%den;
  `statistic`df`p_value`method`alternative`ci!(tstat;df;.htest._tp[alt;tstat;df];"Welch Two Sample t-test";string alt;.htest._tci[alt;df;mx-my;se])
 };
.htest.welch:{[x;y] .htest.welch_alt[x;y;`two.sided]};

/ Paired t-test: reduces to one-sample t-test on differences.
.htest.ttest_paired_alt:{[x;y;alt]
  .htest.validate[(count x)=count y;"x and y must have the same length"];
  res:.htest.ttest1_alt[x-y;0f;alt];
  res[`method]:"Paired t-test";
  res
 };
.htest.ttest_paired:{[x;y] .htest.ttest_paired_alt[x;y;`two.sided]};

/=============================================================================
/ 2. F-Test for Variance Ratio
/=============================================================================

/ F-test for equality of variances: F = var(x) / var(y).
/ Two-sided p-value via the standard min(cdf, 1-cdf) construction. One-sided
/ CIs follow R's var.test: (F/qf(0.95), Inf) for greater, (0, F/qf(0.05)) for less.
.htest.ftest_alt:{[x;y;alt]
  nx:count x;
  ny:count y;
  .htest.validate[(nx>1) and ny>1;"ftest requires at least 2 observations per group"];
  .htest.validate_alt alt;
  vx:.desc.var x;
  vy:.desc.var y;
  fstat:vx%vy;
  df1:nx-1;
  df2:ny-1;
  cdf:.dist.pf[fstat;df1;df2];
  pval:$[alt=`greater;1f-cdf;alt=`less;cdf;2f*$[cdf<0.5;cdf;1f-cdf]];
  ci:$[alt=`greater;(fstat%.dist.qf[0.95;df1;df2];0w);
    alt=`less;(0f;fstat%.dist.qf[0.05;df1;df2]);
    [f_lo:.dist.qf[0.025;df1;df2];f_hi:.dist.qf[0.975;df1;df2];(fstat%f_hi;fstat%f_lo)]];
  `statistic`df`p_value`method`alternative`ci!(fstat;(df1;df2);pval;"F test to compare two variances";string alt;ci)
 };
.htest.ftest:{[x;y] .htest.ftest_alt[x;y;`two.sided]};

/=============================================================================
/ 3. Chi-Squared Tests
/=============================================================================

.htest._is_num_vec:{[v] t:type v; $[t in 5 6 7 8 9h; 1b; 0h=t; all (type each v) in -5 -6 -7 -8 -9h; 0b]};
.htest._has_iinf:{[v]
  t:type v;
  $[5h=t; any 0Wh=abs v;
    6h=t; any 0Wi=abs v;
    7h=t; any 0W=abs v;
    0h=t; any {[x] tx:type x; $[-5h=tx; 0Wh=abs x; -6h=tx; 0Wi=abs x; -7h=tx; 0W=abs x; 0b]} each v;
    0b]
 };

/ Chi-squared goodness-of-fit: sum (O - E)^2 / E, df = k - 1.
.htest.chisq_gof:{[observed;expected]
  .htest.validate[.htest._is_num_vec[observed] and .htest._is_num_vec expected;"observed and expected must be 1-D numeric vectors"];
  .htest.validate[(count observed)=count expected;"observed and expected must have the same length"];
  k:count observed;
  .htest.validate[k>1;"chisq_gof requires at least 2 categories"];
  .htest.validate[(not .htest._has_iinf observed) and not .htest._has_iinf expected;"counts must be finite"];
  obs:"f"$observed;
  expc:"f"$expected;
  .htest.validate[all (obs>=0f) and obs<0w;"observed counts must be finite and non-negative"];
  .htest.validate[all (expc>0f) and expc<0w;"expected counts must be finite and positive"];
  s:max obs,expc;
  so:sum obs%s;
  se:sum expc%s;
  .htest.validate[(so>0f) and 0f<=((1e-8*so&se)-abs so-se);"observed and expected totals must agree within 1e-8 relative tolerance"];
  d:obs-expc;
  chi:sum d*d%expc;
  df:k-1;
  pval:last .special._gammainc_pq[df%2f;chi%2f];
  `statistic`df`p_value`method`alternative`ci!(chi;df;pval;"Chi-squared goodness-of-fit test";"two.sided";(0n;0n))
 };

/ Chi-squared test of independence on a 2-D contingency table.
/ E_ij = (row_i_total * col_j_total) / grand_total. df = (r-1)(c-1).
/ For 2x2 tables, Yates' continuity correction is applied (matching R's
/ chisq.test and scipy's chi2_contingency defaults): replace |O - E| with
/ max(0, |O - E| - 0.5) before squaring.
.htest.chisq_ind:{[tbl]
  .htest.validate[(0h=type tbl) and 1<count tbl;"chisq_ind requires at least a 2x2 table"];
  r:count tbl;
  c:count first tbl;
  .htest.validate[(c>1) and all (.htest._is_num_vec each tbl) and c=count each tbl;"chisq_ind requires a rectangular 2-D numeric matrix of at least 2x2"];
  .htest.validate[not any .htest._has_iinf each tbl;"contingency table entries must be finite"];
  M:"f"$tbl;
  flat:raze M;
  .htest.validate[all (flat>=0f) and flat<0w;"contingency table entries must be finite and non-negative"];
  rowtot:sum each M;
  coltot:sum M;
  .htest.validate[(all rowtot>0f) and all coltot>0f;"row and column totals must be positive"];
  grand:sum rowtot;
  .htest.validate[grand<0w;"contingency table total must be finite"];
  expected:{[g;c;ri] ((ri|c)%g)*ri&c}[grand;coltot;] each rowtot;
  .htest.validate[all raze expected>0f;"expected cell counts underflowed to zero"];
  diff:abs M-expected;
  if[(r=2) and c=2; diff:0f|diff-0.5];
  chi:sum raze diff*diff%expected;
  df:(r-1)*c-1;
  pval:last .special._gammainc_pq[df%2f;chi%2f];
  `statistic`df`p_value`method`alternative`ci!(chi;df;pval;"Pearson's Chi-squared test of independence";"two.sided";(0n;0n))
 };

/=============================================================================
/ 4. One-Way ANOVA
/=============================================================================

/ One-way ANOVA F-test. y is the response vector; grp is the parallel group
/ vector (symbols, longs, anything hashable). F = MS_between / MS_within.
.htest.anova1:{[y;grp]
  .htest.validate[(count y)=count grp;"y and grp must have the same length"];
  n:count y;
  k:count distinct grp;
  .htest.validate[k>1;"anova1 requires at least 2 groups"];
  .htest.validate[n>k;"anova1 requires more observations than groups"];
  my:avg y;
  g:group grp;
  grp_means:value avg each y g;
  grp_cnts:value count each g;
  ssbetween:sum grp_cnts*(grp_means-my) xexp 2;
  sstotal:sum (y-my) xexp 2;
  sswithin:sstotal-ssbetween;
  df1:k-1;
  df2:n-k;
  fstat:(ssbetween%df1)%sswithin%df2;
  pval:1f-.dist.pf[fstat;df1;df2];
  `statistic`df`p_value`method`alternative`ci!(fstat;(df1;df2);pval;"One-way ANOVA";"two.sided";(0n;0n))
 };

/=============================================================================
/ 5. Correlation Test (Pearson)
/=============================================================================

/ t = r * sqrt(n - 2) / sqrt(1 - r^2), df = n - 2.
.htest.cortest_alt:{[x;y;alt]
  .htest.validate[(count x)=count y;"x and y must have the same length"];
  n:count x;
  .htest.validate[n>2;"cortest requires at least 3 observations"];
  .htest.validate_alt alt;
  r:.desc.cor[x;y];
  tstat:(r*sqrt n-2)%sqrt 1f-r*r;
  df:n-2;
  / Fisher z-transformation CI
  r_clamp:$[r>0.9999999;0.9999999;r<neg 0.9999999;neg 0.9999999;r];
  z:0.5*log (1f+r_clamp)%(1f-r_clamp);
  se_z:1f%sqrt n-3f;
  / Transform back via tanh(z) = (exp(2z) - 1) / (exp(2z) + 1)
  tanh:{[zz] e2z:exp 2f*zz; (e2z-1f)%(e2z+1f)};
  ci:$[alt=`greater;(tanh z-.dist.qnorm[0.95;0f;1f]*se_z;1f);
    alt=`less;(-1f;tanh z+.dist.qnorm[0.95;0f;1f]*se_z);
    [z_crit:.dist.qnorm[0.975;0f;1f];z_lo:z-(z_crit*se_z);z_hi:z+(z_crit*se_z);(tanh z_lo;tanh z_hi)]];
  `statistic`df`p_value`method`alternative`ci!(tstat;df;.htest._tp[alt;tstat;df];"Pearson's product-moment correlation";string alt;ci)
 };
.htest.cortest:{[x;y] .htest.cortest_alt[x;y;`two.sided]};

/=============================================================================
/ Wave 5 helpers
/=============================================================================

/ Tie-averaged ranks (1-indexed), shared with .desc.spearman.
.htest._ranks:{[xs] .desc._ranks xs};

/=============================================================================
/ 6. One-Proportion Test
/=============================================================================

/ One-sample z-test for a proportion (normal approximation, no continuity
/ correction). z = (phat - p0) / sqrt(p0 (1 - p0) / n).
.htest.proptest_alt:{[xx;n;p0;alt]
  .htest.validate[(p0>0f) and p0<1f;"p0 must be in (0, 1)"];
  .htest.validate[n>0;"n must be positive"];
  .htest.validate[(xx>=0) and xx<=n;"successes must be in [0, n]"];
  .htest.validate_alt alt;
  phat:xx%n;
  se:sqrt (p0*1f-p0)%n;
  zstat:(phat-p0)%se;
  pval:$[alt=`greater;.dist.pnorm[neg zstat;0f;1f];alt=`less;.dist.pnorm[zstat;0f;1f];2f*.dist.pnorm[neg abs zstat;0f;1f]];
  / Wilson score CI (one-sided: z at 0.95, the unbounded side is 1 or 0)
  z_crit:.dist.qnorm[$[alt=`two.sided;0.975;0.95];0f;1f];
  z2:z_crit*z_crit;
  denom:1f+(z2%n);
  center_num:phat+(z2%(2f*n));
  center:center_num%denom;
  var_term:(phat*(1f-phat)%n)+(z2%(4f*n*n));
  margin:(z_crit*sqrt var_term)%denom;
  ci:$[alt=`greater;(0f|center-margin;1f);alt=`less;(0f;1f&center+margin);(0f|center-margin;1f&center+margin)];
  `statistic`df`p_value`method`alternative`ci!(zstat;0n;pval;"1-sample test for proportion (no continuity correction)";string alt;ci)
 };
.htest.proptest:{[xx;n;p0] .htest.proptest_alt[xx;n;p0;`two.sided]};

/=============================================================================
/ 7. Kolmogorov-Smirnov Test (Wave 5)
/=============================================================================

/ Two-sample KS test. D = max |F_x(t) - F_y(t)| over the pooled support.
/ Two-sided p-value uses the limiting Kolmogorov survival series at
/ lambda = en * D (matching scipy.special.kolmogorov).
/ One-sided: the statistic is D+ = max(Fx-Fy) for greater and D- = max(Fy-Fx)
/ for less. The p-value follows scipy's Hodges approximation (not R's
/ exp(-2 n D^2)): z = sqrt(mn/(m+n)) D, m = max(nx,ny), n = min(nx,ny),
/ p = exp(-2 z^2 - 2 z (m+2n) / (3 sqrt(m n (m+n)))), clipped to [0,1].
.htest.ks_alt:{[x;y;alt]
  nx:count x;
  ny:count y;
  .htest.validate[(nx>0) and ny>0;"both samples must be non-empty"];
  .htest.validate_alt alt;
  pts:asc distinct x,y;
  fx:{[xs;t] (sum xs<=t)%count xs}[x;] each pts;
  fy:{[ys;t] (sum ys<=t)%count ys}[y;] each pts;
  d:$[alt=`greater;max fx-fy;alt=`less;max fy-fx;max abs fx-fy];
  en:sqrt (nx*ny)%nx+ny;
  / scipy.ks_2samp(method='asymp') uses lam = en * D (no Stephens correction).
  / Edge case: D=0 (samples have identical empirical CDFs) -> SF(0) = 1.
  / The asymptotic series sum (-1)^(k-1) at lam=0 doesn't converge, so handle
  / explicitly.
  lam:en*d;
  pval:$[alt<>`two.sided;
    [m:`float$nx|ny;
     n:`float$nx&ny;
     z:(sqrt (m*n)%m+n)*d;
     0f|1f&exp (neg 2f*z*z)-(2f*z*m+2f*n)%3f*sqrt m*n*m+n];
    d=0f;
    1f;
    [ks_terms:1+til 100;
     signs:`float$xexp[-1f;ks_terms-1];
     0f|1f&2f*sum signs*exp neg 2f*(ks_terms*ks_terms)*lam*lam]];
  `statistic`df`p_value`method`alternative`ci!(d;0n;pval;"Two-sample Kolmogorov-Smirnov test";string alt;(0n;0n))
 };
.htest.ks:{[x;y] .htest.ks_alt[x;y;`two.sided]};

/=============================================================================
/ 8. Mann-Whitney U Test (Wave 5)
/=============================================================================

/ sum of t^3 - t over the groups of equal values (rank tie correction)
.htest._ties:{[v] v:(),v; if[0h=type v; v:"f"$v]; t:`float$value count each group v; sum (t*t*t)-t};

/ Hodges-Lehmann CI from w, the sorted Walsh averages (one-sample) or pairwise
/ differences (two-sample), and sig, the tie-corrected sd of the rank statistic
/ between jumps. R's wilcox.test(exact=FALSE, correct=TRUE) solves W(d) = zq
/ with uniroot; W is a step function that jumps only at the values of w, so the
/ root is w at 1-based index ceiling(N/2 - c - zq*sig), c = 0.5 (lower bound)
/ or -0.5 (upper). clamp: R's two-sample code returns the extreme difference
/ when the bound is out of range; the one-sample bound is then null.
.htest._hl_ci:{[w;sig;alt;clamp]
  z:.dist.qnorm[$[alt=`two.sided;0.975;0.95];0f;1f];
  ix:-1+ceiling (0.5*count w)+(-0.5 0.5)+(neg z;z)*sig;
  if[clamp;ix:0|ix&-1+count w];
  b:w ix;
  $[alt=`greater;(b 0;0w);alt=`less;(-0w;b 1);b]
 };

/ Mann-Whitney U (Wilcoxon rank-sum). Two-sided normal approximation with
/ tie correction and continuity correction, matching scipy.stats.mannwhitneyu
/ with method='asymptotic' and use_continuity=True. Returns U1 (sum of ranks
/ of x minus the offset), which is what scipy reports.
.htest.mannwhitney_alt:{[x;y;alt]
  x:(),x;
  y:(),y;
  nx:count x;
  ny:count y;
  .htest.validate[(nx>0) and ny>0;"both samples must be non-empty"];
  .htest.validate_alt alt;
  Nt:nx+ny;
  combined:x,y;
  ranks:.htest._ranks combined;
  Rx:$[any null ranks;0n;sum nx#ranks];
  U1:Rx-(nx*nx+1f)%2f;
  mu:(nx*ny)%2f;
  var_u:((nx*ny)%12f)*((Nt+1f)-(.htest._ties combined)%Nt*Nt-1f);
  / Continuity correction; the upper tail is the CDF of the negated z.
  sig:sqrt var_u;
  pval:$[alt=`greater;.dist.pnorm[neg ((U1-mu)-0.5)%sig;0f;1f];
    alt=`less;.dist.pnorm[((U1-mu)+0.5)%sig;0f;1f];
    1f&2f*.dist.pnorm[neg ((abs U1-mu)-0.5)%sig;0f;1f]];
  / Hodges-Lehmann CI for the shift. Between jumps only within-sample ties
  / exist, so sig_c uses them, not the pooled ties of the test.
  / ponytail: materializes all nx*ny differences (~1.4 s, ~80 MB at the cap);
  / above 1e7 the CI is not computed. Upgrade: O(n log n) selection (Monahan 1984).
  ci:$[(null U1) or 1e7<nx*ny;0n 0n;
    .htest._hl_ci[asc raze ("f"$x)-\:"f"$y;sqrt ((nx*ny)%12f)*(Nt+1f)-((.htest._ties x)+.htest._ties y)%Nt*Nt-1f;alt;1b]];
  `statistic`df`p_value`method`alternative`ci!(U1;0n;pval;"Mann-Whitney U test (Wilcoxon rank-sum)";string alt;ci)
 };
.htest.mannwhitney:{[x;y] .htest.mannwhitney_alt[x;y;`two.sided]};

/ Overflow-safe median (avoids x+x overflow inside built-in med near 1e308)
.htest._med:{[v] s:asc "f"$v; k:count s; $[k mod 2; s k div 2; (0.5*s -1+k div 2)+0.5*s k div 2]};

/ Hodges-Lehmann shift estimate: median of all differences x_i - y_j (R's
/ "difference in location"). O(nx*ny) time and memory.
.htest.hl_shift:{[x;y]
  x:(),x; y:(),y;
  .htest.validate[(0<count x) and 0<count y;"both samples must be non-empty"];
  if[(any null x) or any null y; :0n];
  .htest._med raze ("f"$x)-\:"f"$y
 };

/=============================================================================
/ 9. Wilcoxon Signed-Rank Test (Wave 5)
/=============================================================================

/ Signed-rank statistic of d with zero differences dropped: (W+; its null
/ mean; its tie-corrected sd).
.htest._wsr:{[d]
  d:d where not d=0f;
  n:count d;
  ranks:.htest._ranks abs d;
  wp:$[any null ranks;0n;sum `float$ranks where d>0f];
  (wp;(n*n+1f)%4f;sqrt ((n*(n+1f)*(2f*n)+1f)%24f)-(.htest._ties abs d)%48f)
 };

/ Walsh averages (d_i + d_j)/2 for i <= j (halved first to avoid overflow)
.htest._walsh:{[d] h:0.5*"f"$d; raze (til count d)_'h+\:h};

/ Hodges-Lehmann CI for the pseudomedian of d (zeros dropped). Between jumps
/ |d_i - s| ties only where d values are equal, so sig_c uses the ties of d,
/ not of |d|. R first evaluates W at the extreme shifts min d and max d and,
/ unless they reach the critical value, lowers the confidence level with a
/ warning; that bound is null here. R tests less against z(0.975), not
/ z(0.95); mirrored for parity.
.htest._hl_ci1:{[d;alt]
  n:count d;
  wz:{[alt;d;s] r:.htest._wsr d-s; zd:r[0]-r 1; (zd-$[alt=`greater;0.5;alt=`less;-0.5;0.5*signum zd])%r 2};
  wlo:wz[alt;d;min d];
  whi:wz[alt;d;max d];
  z:.dist.qnorm[$[alt=`greater;0.95;0.975];0f;1f];
  okl:(not null wlo) and wlo>=z;
  okh:(not null whi) and whi<=neg z;
  ci:.htest._hl_ci[asc .htest._walsh d;sqrt ((n*(n+1f)*(2f*n)+1f)%24f)-(.htest._ties d)%48f;alt;0b];
  $[alt=`two.sided;$[okl and okh;ci;0n 0n];alt=`greater;$[okl;ci;(0n;0w)];$[okh;ci;(-0w;0n)]]
 };

/ Wilcoxon signed-rank for paired samples. Drops zero differences, ranks
/ |d| with ties averaged, computes W+. Two-sided normal approximation with
/ tie correction and continuity correction, matching
/ scipy.stats.wilcoxon(method='approx', correction=True). Returns W+ as the
/ statistic (scipy reports min(W+, W-); we adjust in the tieout test).
.htest.wilcoxon_alt:{[x;y;alt]
  x:(),x; y:(),y;
  .htest.validate[(count x)=count y;"x and y must have the same length"];
  d:("f"$x)-"f"$y;
  d:d where not d=0f;
  n:count d;
  .htest.validate[n>0;"all paired differences are zero"];
  .htest.validate_alt alt;
  r:.htest._wsr d;
  W_plus:r 0;
  mu:r 1;
  sig:r 2;
  / Continuity correction; the upper tail is the CDF of the negated z.
  pval:$[alt=`greater;.dist.pnorm[neg ((W_plus-mu)-0.5)%sig;0f;1f];
    alt=`less;.dist.pnorm[((W_plus-mu)+0.5)%sig;0f;1f];
    1f&2f*.dist.pnorm[neg ((abs W_plus-mu)-0.5)%sig;0f;1f]];
  / ponytail: materializes all n(n+1)/2 Walsh averages (~1.3 s, ~80 MB at the
  / cap); above 1e7 the CI is not computed. Upgrade: O(n log n) selection (Monahan 1984).
  ci:$[(null W_plus) or 1e7<0.5*n*n+1;0n 0n;.htest._hl_ci1[d;alt]];
  `statistic`df`p_value`method`alternative`ci!(W_plus;0n;pval;"Wilcoxon signed-rank test";string alt;ci)
 };
.htest.wilcoxon:{[x;y] .htest.wilcoxon_alt[x;y;`two.sided]};

/ Hodges-Lehmann pseudomedian of x - y: median of the Walsh averages of the
/ non-zero differences (R's "(pseudo)median"; R also drops zeros).
/ O(n^2) time and memory.
.htest.hl_pseudomedian:{[x;y]
  x:(),x; y:(),y;
  .htest.validate[(count x)=count y;"x and y must have the same length"];
  if[(any null x) or any null y; :0n];
  d:("f"$x)-"f"$y;
  d:d where not d=0f;
  .htest.validate[0<count d;"all paired differences are zero"];
  .htest._med .htest._walsh d
 };

/=============================================================================
/ 10. Jarque-Bera Normality Test (Wave 5)
/=============================================================================

/ JB = n/6 * (S^2 + (K - 3)^2 / 4) using BIASED (type-1) skewness and kurtosis
/ moments, matching scipy.stats.jarque_bera. Under H0, JB ~ chi^2(2).
.htest.jarque_bera:{[xx]
  n:count xx;
  .htest.validate[n>=4;"jarque_bera requires at least 4 observations"];
  m:avg xx;
  d:xx-m;
  m2:(sum d xexp 2)%n;
  m3:(sum d xexp 3)%n;
  m4:(sum d xexp 4)%n;
  S:m3%m2 xexp 1.5;
  K_excess:(m4%m2 xexp 2)-3f;
  jb:(n%6f)*(S*S)+(K_excess*K_excess)%4f;
  pval:last .special._gammainc_pq[1f;jb%2f];
  `statistic`df`p_value`method`alternative`ci!(jb;2;pval;"Jarque-Bera normality test";"two.sided";(0n;0n))
 };

/=============================================================================
/ 11. Shapiro-Wilk Normality Test (Wave 5)
/=============================================================================

/ Shapiro-Wilk W via Royston (1992) weight construction (Algorithm AS R94).
/ For n in [12, 5000] the p-value uses Royston's log-normal transformation
/ of log(1 - W); see Royston 1992 "Approximating the Shapiro-Wilk W-test for
/ non-normality." Tolerance vs scipy is ~1e-4 for W, ~1e-3 for p-value at
/ moderate n; documented as a known precision floor.
.htest.shapiro:{[xx]
  n:count xx;
  .htest.validate[(n>=4) and n<=5000;"shapiro requires 4 <= n <= 5000"];
  sx:asc xx;
  mn:avg xx;
  s2:sum (xx-mn) xexp 2;
  / m_i = Phi^-1((i - 3/8) / (n + 1/4))
  i_vec:1f+til n;
  m:.dist.qnorm[(i_vec-0.375)%n+0.25;0f;1f];
  cc:sqrt sum m*m;
  uu:1f%sqrt n;
  / Royston polynomial coefficients for a_n and a_{n-1}
  a_n:(((((neg 2.706056)*uu xexp 5)+4.434685*uu xexp 4)-2.071190*uu xexp 3)-0.147981*uu xexp 2)+(0.221157*uu)+m[n-1]%cc;
  a_n1:(((((neg 3.582633)*uu xexp 5)+5.682633*uu xexp 4)-1.752460*uu xexp 3)-0.293762*uu xexp 2)+(0.042981*uu)+m[n-2]%cc;
  / Solve for e^2 using m^T m - 2 m_n^2 - 2 m_{n-1}^2 and 1 - 2 a_n^2 - 2 a_{n-1}^2
  mm:sum m*m;
  num:(mm-2f*m[n-1]*m[n-1])-2f*m[n-2]*m[n-2];
  den:(1f-2f*a_n*a_n)-2f*a_n1*a_n1;
  e_:sqrt num%den;
  / Build a-vector: a[0] = -a_n, a[1] = -a_{n-1}, a[n-2] = a_{n-1}, a[n-1] = a_n,
  / a[i] = m_i / e for i in 2..n-3 (0-indexed).
  a:n#0f;
  a[0]:neg a_n;
  a[1]:neg a_n1;
  a[n-2]:a_n1;
  a[n-1]:a_n;
  mid_idx:2+til n-4;
  a[mid_idx]:m[mid_idx]%e_;
  / W statistic
  num_w:sum a*sx;
  W:(num_w*num_w)%s2;
  / p-value via Royston transformation. For n in [12, 5000] use log(1-W) form;
  / for n in [4, 11] use Royston's (1993) gamma-transform polynomial form.
  / Royston 1992 coefficients (n in [12, 5000]):
  /   mu  = 0.0038915*g^3 - 0.083751*g^2 - 0.31082*g - 1.5861
  /   sig = exp(0.0030302*g^2 - 0.082676*g - 0.4803)
  / Parenthesise each subtraction left-to-right so q's right-associative `-`
  / doesn't flip signs (the trap that initially gave us mu = ... + 1.5861).
  pval:$[n>=12;
    [g:log n;
     mu_y:(((0.0038915*g xexp 3)-0.083751*g*g)-0.31082*g)-1.5861;
     sig_y:exp ((0.0030302*g*g)-0.082676*g)-0.4803;
     yval:log 1f-W;
     z:(yval-mu_y)%sig_y;
     .dist.pnorm[neg z;0f;1f]];
    / n in [4, 11]: Royston (1993) polynomial transform (exact scipy match)
    n<12;
    [uu:"f"$n;
     gam_val:(neg 2.273)+0.459*uu;
     w_small:1f-W;
     arg_inner:gam_val-(log w_small);
     y_s:neg log arg_inner;
     mu_s:((((neg 0.0006714)*uu xexp 3)+0.025054*uu xexp 2)-0.39978*uu)+0.5440;
     sig_s:exp ((((neg 0.0020322)*uu xexp 3)+0.062767*uu xexp 2)-0.77857*uu)+1.3822;
     z:(y_s-mu_s)%sig_s;
     .dist.pnorm[neg z;0f;1f]];
    0n];
  `statistic`df`p_value`method`alternative`ci!(W;0n;pval;"Shapiro-Wilk normality test";"two.sided";(0n;0n))
 };
