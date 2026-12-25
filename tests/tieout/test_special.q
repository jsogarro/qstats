/ test_special.q — Tie-out tests for special functions
/ Compare against scipy reference values

-1 "\n--- Special Functions Tie-Out Tests ---";

/ Load reference data
ref_json:read0 `:tests/reference/special.json;
ref:.j.k raze ref_json;

/ Test lgamma
-1 "\nTesting .special.lgamma:";
lgamma_data:ref`lgamma;
lgamma_x:lgamma_data[`inputs][`x];
lgamma_expected:lgamma_data[`outputs][`y];
lgamma_actual:.special.lgamma lgamma_x;
{.tst.assert_approx["lgamma(x=",string[x],")";y;z;1e-10]}'[lgamma_x;lgamma_actual;lgamma_expected];

/ Test betainc
-1 "\nTesting .special.betainc:";
betainc_cases:ref`betainc;
{[case]
  aa:case`a;
  bb:case`b;
  x_vals:case`x;
  y_expected:case`y;
  {[aa;bb;xv;ye]
    act:.special.betainc[xv;aa;bb];
    nm:"betainc(x=",string[xv],", a=",string[aa],", b=",string[bb],")";
    .tst.assert_approx[nm;act;ye;1e-8];
  }[aa;bb;;] '[x_vals;y_expected];
 } each betainc_cases;

/ Test gammainc
-1 "\nTesting .special.gammainc:";
gammainc_cases:ref`gammainc;
{[case]
  aa:case`a;
  x_vals:case`x;
  y_expected:case`y;
  {[aa;xv;ye]
    act:.special.gammainc[aa;xv];
    nm:"gammainc(a=",string[aa],", x=",string[xv],")";
    .tst.assert_approx[nm;act;ye;1e-8];
  }[aa;;] '[x_vals;y_expected];
 } each gammainc_cases;

/ Direct gammainc_cf Lentz floor guard, edge cases, and large-a Temme checks
.tst.assert_approx["gammainc_cf(a=3, x=2)";.special.gammainc_cf[3f;2f];0.6766764161830636;1e-12];
.tst.assert_equal["gammainc subnormal a=1e-310 x=0.5";.special.gammainc[1e-310;0.5];1f];
.tst.assert_equal["gammainc large a=1e5 x=0w";.special.gammainc[1e5;0w];1f];
.tst.assert_equal["gammainc negative x=-1";.special.gammainc[2f;-1f];0f];
.tst.assert_equal["gammainc Temme extreme lower tail a=1e6 x=1e-20";.special.gammainc[1e6;1e-20];0f];
.tst.assert_approx["gammainc Temme(a=1e5, x=99000)";.special.gammainc[1e5;99000f];0.00075741992117476836;1e-8];
.tst.assert_approx["gammainc Temme(a=1e5, x=100000)";.special.gammainc[1e5;100000f];0.50042052211036514;1e-8];
.tst.assert_approx["gammainc Temme(a=1e5, x=101000)";.special.gammainc[1e5;101000f];0.99919157848707441;1e-8];
.tst.assert_approx["gammainc Temme(a=1e8, x=99970000)";.special.gammainc[1e8;99970000f];0.0013487164491615545;1e-8];
.tst.assert_approx["gammainc Temme(a=1e8, x=100000000)";.special.gammainc[1e8;100000000f];0.50001329807601413;1e-8];
.tst.assert_approx["gammainc Temme(a=1e8, x=100030000)";.special.gammainc[1e8;100030000f];0.99864891989839799;1e-8];
