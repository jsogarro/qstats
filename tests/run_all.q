/ run_all.q — Master test runner for qstats
/ Usage: q tests/run_all.q
/ Exit code: 0 = all pass, 1 = any fail

/ Load library (QSTATS_LIB names another build of it, e.g. the single-file bundle)
{[p]
  s:hsym `$$["/"=first p;p;"./",p];
  if[not -11h=type key s;'p,". OS reports: No such file or directory"];
  if[not any p in " \t\n\r";:system "l ",$[("/"=first p) or p like "./*";p;"./",p]];
  f:string last ` vs s;
  if[any " "=f;'p," (space in filename unsupported by \\l)"];
  d:{$[count x;x;enlist "/"]} 1_string first ` vs s;
  o:system "cd";
  if[any (p,o) in "\t\n\r";'($[any p in "\t\n\r";p;o])," (control whitespace in path)"];
  cd:{system "cd ",($["/"=first x;"";"./"]),($[x~enlist "/";"";x]),"/."};
  cd d; r:@[{system "l ",x;`ok};f;{x}]; cd o;
  if[not r~`ok;'r];
 } {$[count x;x;"src/load.q"]} getenv `QSTATS_LIB;

/ Test framework
.tst.pass:0;
.tst.fail:0;
.tst.failures:();

.tst._num_atom:{(0>type x) and (abs type x) within 5 9h};
.tst._num_list:{(type x) in 0 5 6 7 8 9h};
.tst._to_float:{
  t:type x;
  $[(t=-5h) and 0Wh=abs x; $[x>0;0w;-0w];
    (t=-6h) and 0Wi=abs x; $[x>0;0w;-0w];
    (t=-7h) and 0W=abs x;  $[x>0;0w;-0w];
    `float$x]
 };
.tst._approx_val:{[a;e;tol]
  $[.tst._num_atom[a] and .tst._num_atom[e];
    [af:.tst._to_float a; ef:.tst._to_float e;
     $[(null af) or null ef; 0b;
       (0w=abs af) or 0w=abs ef; af=ef;
       (tol<1f) and ((type a) in -5 -6 -7h) and (type e) in -5 -6 -7h; a=e;
       tol>=abs af-ef]];
    .tst._num_list[a] and .tst._num_list[e] and (count a)=count e;
    $[0=count a; 1b; all .tst._approx_val[;;tol]'[a;e]];
    0b]
 };
.tst._approx_ok:{[actual;expected;tol]
  $[.tst._num_atom tol;
    [tf:.tst._to_float tol;
     $[(not null tf) and (tf>=0f) and tf<0w; .tst._approx_val[actual;expected;tf]; 0b]];
    0b]
 };

.tst.assert_approx:{[nm;actual;expected;tol]
  $[.tst._approx_ok[actual;expected;tol];
    [.tst.pass+:1; -1 "  PASS: ",nm];
    [.tst.fail+:1; .tst.failures,:enlist nm; -1 "  FAIL: ",nm," actual=",(-3!actual)," expected=",-3!expected]]
 };

.tst._throws_msg:{[f] @[{x[]; ""}; f; {x}]};
.tst._is_invalid_arg_msg:{[msg] msg like "invalid_arg:*"};
.tst._throws_ok:{[f] .tst._is_invalid_arg_msg .tst._throws_msg f};
.tst.assert_throws:{[nm;f]
  msg:.tst._throws_msg f;
  $[.tst._is_invalid_arg_msg msg;
    [.tst.pass+:1; -1 "  PASS: ",nm];
    [.tst.fail+:1; .tst.failures,:enlist nm;
     -1 "  FAIL: ",nm,$[0=count msg;" (expected signal)";" (unexpected signal: ",msg,")"]]]
 };

.tst.assert_equal:{[nm;actual;expected]
  ok:actual~expected;
  $[ok;
    [.tst.pass+:1; -1 "  PASS: ",nm];
    [.tst.fail+:1; .tst.failures,:enlist nm; -1 "  FAIL: ",nm," actual=",(-3!actual)," expected=",-3!expected]
  ];
 };

.tst.assert:{[nm;cond]
  $[cond;
    [.tst.pass+:1; -1 "  PASS: ",nm];
    [.tst.fail+:1; .tst.failures,:enlist nm; -1 "  FAIL: ",nm]
  ];
 };

/ Shared matrix/vector shape and NaN/Inf-safe max abs/rel error helpers
.tst._shape:{[x]
  t:type x;
  $[(0>t) and (abs t) within 5 9h; `long$();
    t in 5 6 7 8 9h; enlist count x;
    0h=t; $[0=count x; enlist 0;
            all (`float$())~/:x; (count x;0);
            (0<count first x) and all (.la._is_num_vec each x) and (count first x)=count each x;
              (count x;count first x);
            enlist -1];
    enlist -2]
 };
.tst._max_err:{[a;b]
  sa:.tst._shape a; sb:.tst._shape b;
  if[(not sa~sb) or $[0=count sa;0b;0>first sa]; :0w];
  if[(.la._has_int_inf a) or .la._has_int_inf b; :0w];
  ea:"f"$raze a; eb:"f"$raze b;
  if[(any null ea) or any null eb; :0n];
  if[(any 0w=abs ea) or any 0w=abs eb; :0w];
  $[0=count ea; 0f; max abs ea-eb]
 };
.tst._max_rel:{[a;b]
  e:.tst._max_err[a;b];
  if[(null e) or 0w=e; :e];
  eb:"f"$raze b;
  mx:$[0=count eb; 0f; max abs eb];
  $[0f=mx; $[0f=e; 0f; 0w]; e%mx]
 };

/ Load and run tie-out tests (reference JSON must exist)
-1 "\n=== qstats Test Suite ===\n";

/ Check if reference files exist
ref_files:`special`distributions`linalg`descriptive`htest`nonparam`diagnostics`dist_extra`la_core`la_tools`numdiff_root`opt_core`opt_extra`model_helpers`mle`substrate_cont`substrate_disc_test`noncentral;
ref_exists:all {-11h=type key ` sv `:tests/reference,`$(string x),".json"} each ref_files;
if[not ref_exists; -2 "ERROR: Reference files not found. Run: python3 tests/reference/gen_all.py"; exit 1];

/ Load tie-out tests (system commands must be at top level, not in if)
\l tests/tieout/test_special.q
\l tests/tieout/test_distributions.q
\l tests/tieout/test_descriptive.q
\l tests/tieout/test_htest.q
\l tests/tieout/test_nonparam.q
\l tests/tieout/test_diagnostics.q
\l tests/tieout/test_dist_extra.q
\l tests/tieout/test_alt.q
\l tests/tieout/test_la_core.q
\l tests/tieout/test_la_tools.q
\l tests/tieout/test_numdiff_root.q
\l tests/tieout/test_opt_core.q
\l tests/tieout/test_opt_extra.q
\l tests/tieout/test_model.q
\l tests/tieout/test_mle.q
\l tests/tieout/test_substrate_cont.q
\l tests/tieout/test_substrate_disc_test.q
\l tests/tieout/test_noncentral.q
\l tests/unit/test_linalg.q
\l tests/unit/test_la_core.q
\l tests/unit/test_la_tools.q
\l tests/unit/test_validation.q
\l tests/unit/test_random_variates.q
\l tests/unit/test_random_moments.q
\l tests/unit/test_descriptive_extras.q
\l tests/unit/test_htest_validation.q
\l tests/unit/test_nonparam_validation.q
\l tests/unit/test_diagnostics_validation.q
\l tests/unit/test_dist_extra_validation.q
\l tests/unit/test_alt_unit.q
\l tests/unit/test_numdiff_root.q
\l tests/unit/test_opt_core.q
\l tests/unit/test_opt_extra.q
\l tests/unit/test_model.q
\l tests/unit/test_mle.q
\l tests/unit/test_substrate_cont.q
\l tests/unit/test_substrate_disc_test.q
\l tests/unit/test_noncentral.q

/ Summary
-1 "\n============================================================";
-1 "  RESULTS: ",string[.tst.pass]," passed, ",string[.tst.fail]," failed";
if[0<.tst.fail; -1 "  FAILURES: ",", " sv .tst.failures];
-1 "============================================================";

exit $[0=.tst.fail;0;1];
