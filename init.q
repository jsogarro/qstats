/ init.q — KDB-X / PeachQ module entry for qstats
/ Loads src/load.q quietly from this directory and exports all eight namespaces.
/ Usage (PeachQ >= 0.94, KDB-X): qs:use`qstats
{[p]
  d:$[(10h=type p) and 0<count p;{$[count x;x;enlist "/"]} 1_string first ` vs hsym `$$["/"=first p;p;"./",p];"."];
  da:$[d~enlist "/";"";d];
  s:da,"/src";
  a:$[("/"=first s) or s like "./*";s;"./",s];
  f:a,"/load.q";
  if[not -11h=type key hsym `$f;'(s,"/load.q"),". OS reports: No such file or directory"];
  q0:getenv `QSTATS_QUIET;
  setenv[`QSTATS_QUIET;enlist "1"];
  r:$[not any s in " \t\n\r";
    @[{system "l ",x;`ok};f;{x}];
    [o:system "cd";
     if[any (s,o) in "\t\n\r";
       setenv[`QSTATS_QUIET;q0];
       '($[any s in "\t\n\r";s;o])," (control whitespace in path)"];
     cd:{system "cd ",($["/"=first x;"";"./"]),($[x~enlist "/";"";x]),"/."};
     cd s;
     res:@[{system "l load.q";`ok};::;{x}];
     cd o;
     res]];
  setenv[`QSTATS_QUIET;q0];
  if[not r~`ok;'r];
 }[{(reverse value x) 2}{}];

export:`la`special`dist`desc`htest`lm`diag`opt!(.la;.special;.dist;.desc;.htest;.lm;.diag;.opt);
