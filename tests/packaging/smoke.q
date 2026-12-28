/ Prints the marker only when all ten namespaces answer, they are the only
/ user namespaces, the root and .t stay clean, and the working directory is unchanged.
{
  chk:{[v;e] $[-9h=type v;(not null v) and 1e-6>abs e-v;0b]};
  m:.lm.fit[(1 1f;1 2f;1 3f;1 4f);1 2 3 5f];
  ok:all (
    chk[.dist.pnorm[0f;0f;1f];0.5];
    chk[.special.betainc[0.5;2f;2f];0.5];
    chk[.la.det[(1 0f;0 2f)];2f];
    chk[.la.logdet_symm[(2 1f;1 2f);()!()];log 3f];
    chk[.desc.sd 1 2 3f;1f];
    chk[.htest.ttest1[1 2 3 4 5f;3f]`p_value;1f];
    chk[.diag.durbin_watson[m]`statistic;67%30];
    chk[.opt.brent[{x-2f};0f;5f;()!()]`x;2f];
    chk[.opt.grad[{x*x};3f];6f];
    chk[.model.aic[-3f;10;2];10f];
    (all .t.ns0 in key `) and (asc (key `) except .t.ns0,`t)~asc `la`special`dist`desc`htest`diag`lm`opt`model`mle;
    0=count key `.;
    (asc ``cwd`ns0)~asc key `.t;
    .t.cwd~system "cd"
  );
  -1 $[ok;"SMOKE OK";"SMOKE FAIL"];
  exit $[ok;0;1];
 }[];
