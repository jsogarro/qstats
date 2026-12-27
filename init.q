/ init.q — KDB-X / PeachQ module entry for qstats
/ Loads src/load.q quietly from this directory and exports all eight namespaces.
/ Usage (PeachQ >= 0.94, KDB-X): qs:use`qstats
/ `(reverse value x) 2` is the source file path where the lambda was defined.
{[p]
  d:$[(10h=type p) and 0<count p;{$[count x;x;enlist "/"]} 1_string first ` vs hsym `$$["/"=first p;p;"./",p];"."];
  da:$[d~enlist "/";"";d];
  s:da,"/src";
  f:s,"/load.q";
  / Stat before \l so a missing file fails instead of falling back to QHOME.
  if[not -11h=type key hsym `$f;'f,". OS reports: No such file or directory"];
  / Inside .m / .m.*, src/load.q suppresses the banner itself so OS environ is
  / untouched; outside a module context, scope QSTATS_QUIET strictly around \l.
  ld:{[t]
    inm:((system "d")=`.m) or (string system "d") like ".m.*";
    q0:getenv `QSTATS_QUIET;
    mut:(not inm) and not (0<count q0) and not q0~enlist "0";
    if[mut;setenv[`QSTATS_QUIET;enlist "1"]];
    r:@[{system "l ",x;`ok};t;{x}];
    if[mut;setenv[`QSTATS_QUIET;q0]];
    r
   };
  pq:99h=type @[value;".z.v";0];
  r:$[(not any s in "\t\n\r") and (not " " in s) or pq and not s like "* /*";
    ld f;
    [o:system "cd";
     if[any (s,o) in "\t\n\r";'($[any s in "\t\n\r";s;o])," (control whitespace in path)"];
     if[pq and ((s,"/.") like "* /*") or (o,"/.") like "* /*";'($[(s,"/.") like "* /*";s;o])," (trailing space in path)"];
     / Trailing /. stops \cd from trimming trailing spaces and creating a ghost dir.
     cd:{system "cd ",($["/"=first x;"";"./"]),($[x~enlist "/";"";x]),"/."};
     cd s;
     res:ld "load.q";
     cd o;
     res]];
  if[not r~`ok;'r];
 }[{(reverse value x) 2}{}];

if[((system "d")=`.m) or (string system "d") like ".m.*";
  export:`la`special`dist`desc`htest`lm`diag`opt!(.la;.special;.dist;.desc;.htest;.lm;.diag;.opt)];
