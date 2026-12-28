/ init.q — KDB-X / PeachQ module entry for qstats
/ Loads src/load.q quietly from this directory and exports all ten namespaces.
/ Usage (PeachQ >= 0.94, KDB-X): qs:use`qstats
{[p]
  d:$[(10h=type p) and 0<count p;{$[count x;x;enlist "/"]} 1_string first ` vs hsym `$$["/"=first p;p;"./",p];"."];
  da:$[d~enlist "/";"";d];
  s:da,"/src";
  f:s,"/load.q";
  / Stat before \l so a missing file fails instead of falling back to QHOME.
  if[not -11h=type key hsym `$f;'f,". OS reports: No such file or directory"];
  ld:{[t]
    set_q:(not ((system "d")=`.m) or (string system "d") like ".m.*") and not 1b~@[value;".Q._qstats_quiet";0b];
    if[set_q;.Q._qstats_quiet:1b];
    r:@[{system "l ",x;`ok};t;{x}];
    if[set_q;`.Q set (enlist `$"_qstats_quiet") _ .Q];
    r
   };
  pq:(99h=type @[value;".z.v";0]) and 100h=type @[value;".help.i.r";0];
  r:$[(not any s in "\t\n\r") and (not " " in s) or pq and not s like "* /*";
    ld f;
    [o:system "cd";
     if[any (s,o) in "\t\n\r";'($[any s in "\t\n\r";s;o])," (control whitespace in path)"];
     if[pq;'s," (trailing space in path)"];
     / Trailing /. stops \cd from trimming trailing spaces and creating a ghost dir.
     cd:{system "cd ",($["/"=first x;"";"./"]),($[x~enlist "/";"";x]),"/."};
     cd s;
     res:ld "./load.q";
     cd o;
     res]];
  if[not r~`ok;'r];
 }[{(reverse value x) 2}{}];

if[((system "d")=`.m) or (string system "d") like ".m.*";
  export:`la`special`dist`desc`htest`lm`diag`opt`model`mle!(.la;.special;.dist;.desc;.htest;.lm;.diag;.opt;.model;.mle)];
