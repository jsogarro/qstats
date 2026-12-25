/ Prints the marker only when the library answers, it defines the seven namespaces
/ and nothing else, and the working directory is unchanged.
ok:(1e-6>abs 0.5-.dist.pnorm[0f;0f;1f]) and ((asc (key `) except `q`Q`h`j`o`t)~asc `la`special`dist`desc`htest`diag`lm) and (0=count key `.) and .t.cwd~system "cd";
-1 $[ok;"SMOKE OK";"SMOKE FAIL"];
exit 0;
