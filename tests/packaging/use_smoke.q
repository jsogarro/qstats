/ Verify PeachQ / KDB-X module entry (`use`qstats`): exports all eight
/ namespaces, keeps global namespaces intact, preserves cwd and QSTATS_QUIET,
/ and is idempotent on repeated `use`.
.t.cwd:system "cd";
.t.d:system "d";
.t.ns0:key `;
.t.root0:key `.;
.t.quiet:getenv `QSTATS_QUIET;
.t.qs:use`qstats;
{
  qs:.t.qs;
  qs2:use`qstats;
  chk:{[v;e] $[-9h=type v;(not null v) and 1e-6>abs e-v;0b]};
  ns:`la`special`dist`desc`htest`lm`diag`opt;
  m:.t.qs.lm.fit[(1 1f;1 2f;1 3f;1 4f);1 2 3 5f];
  mg:.lm.fit[(1 1f;1 2f;1 3f;1 4f);1 2 3 5f];
  ok:all (
    (99h=type qs) and (key qs)~ns;
    qs~qs2;
    all {[qs;k] qs[k]~value ` sv `,k}[qs] each ns;
    chk[.t.qs.dist.pnorm[0f;0f;1f];0.5];
    chk[qs[`dist;`pnorm][0f;0f;1f];0.5];
    chk[.t.qs.special.betainc[0.5;2f;2f];0.5];
    chk[.t.qs.la.det[(1 0f;0 2f)];2f];
    chk[.t.qs.desc.sd 1 2 3f;1f];
    chk[.t.qs.htest.ttest1[1 2 3 4 5f;3f]`p_value;1f];
    chk[.t.qs.diag.durbin_watson[m]`statistic;67%30];
    chk[.t.qs.opt.brent[{x-2f};0f;5f;()!()]`x;2f];
    chk[.t.qs.opt.grad[{x*x};3f];6f];
    chk[.dist.pnorm[0f;0f;1f];0.5];
    chk[.diag.durbin_watson[mg]`statistic;67%30];
    chk[.opt.brent[{x-2f};0f;5f;()!()]`x;2f];
    (`m in key `) and (asc (key `) except .t.ns0,`m`t)~asc ns;
    ((key `.)~.t.root0) and 0=count (key `.) except `;
    (asc ``cwd`d`ns0`root0`quiet`qs)~asc key `.t;
    .t.d~system "d";
    .t.cwd~system "cd";
    .t.quiet~getenv `QSTATS_QUIET
  );
  -1 $[ok;"USE SMOKE OK";"USE SMOKE FAIL"];
  exit $[ok;0;1];
 }[];
