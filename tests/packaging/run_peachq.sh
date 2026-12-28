#!/bin/sh
# PeachQ packaging tests: `use`qstats` module entry, quiet load (QSTATS_QUIET),
# path-with-space handling, and error restoration on PeachQ >= 0.94.
# Usage: PEACHQ_Q=/path/to/q sh tests/packaging/run_peachq.sh
set -u
unset CDPATH QSTATS_QUIET QPATH QHOME QINIT QCFG
PQ=${PEACHQ_Q:-${QCMD:-}}
: "${PQ:?set PEACHQ_Q or QCMD to the PeachQ q binary}"
case $PQ in
  */*) ;;
  *) _pq=$(command -v -- "$PQ" 2>/dev/null) && case $_pq in */*) PQ=$_pq ;; esac ;;
esac
case $PQ in
  /*) ;;
  */*)
    _pq_dir=$(cd -P "$(dirname "./$PQ")" && pwd -P) || exit 1
    _pq_base=$(basename "./$PQ") || exit 1
    PQ="${_pq_dir%/}/$_pq_base"
    ;;
esac
W=$(cd "$(dirname "$0")/../.." && pwd -P) || exit 1
T=$(mktemp -d) && T=$(cd "$T" && pwd -P) || exit 1
case $T in
  *[[:space:]]*|*:*)
    rm -rf "$T"
    T=$(mktemp -d /tmp/qstats-pq.XXXXXX) && T=$(cd "$T" && pwd -P) || exit 1
    ;;
esac
[ -n "$T" ] && [ -d "$T" ] || exit 1
trap 'rm -rf "$T"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP
trap 'exit 141' PIPE
pass=0; fail=0

check_exact(){
  nm=$1; dir=$2; want=$3; shift 3
  out=$(cd "$dir" && { "$@" </dev/null 2>&1; r=$?; printf x; exit "$r"; }); rc=$?
  want_x=$(printf '%s\nx' "$want")
  if [ "$rc" -eq 0 ] && [ "$out" = "$want_x" ]; then pass=$((pass+1)); echo "  PASS: $nm"
  else fail=$((fail+1)); echo "  FAIL: $nm (rc=$rc)"; printf '%s\n' "${out%x}" | head -n 8 | sed 's/^/        /'; fi
}
check_val(){
  nm=$1; want=$2; val=$3
  if printf '%s\n' "$val" | grep -q -- "$want"; then pass=$((pass+1)); echo "  PASS: $nm"
  else fail=$((fail+1)); echo "  FAIL: $nm"; printf '%s\n' "$val" | head -n 8 | sed 's/^/        /'; fi
}

tab_mod=$(printf '%s/mod\ttab' "$T")
tab_cwd=$(printf '%s/caller\ttab' "$T")
mkdir -p "$T/mod/qstats" "$T/mod sp/qstats" "$tab_mod/qstats" \
  "$T/broken/qstats" "$T/broken sp/qstats" "$T/missing/qstats" "$T/qh_decoy/src" "$T/other" "$T/trail /qstats" "$tab_cwd" || exit 1
for d in "$T/mod/qstats" "$T/mod sp/qstats" "$tab_mod/qstats" "$T/broken/qstats" "$T/broken sp/qstats" "$T/trail /qstats"; do
  cp -R "$W/src" "$d/" || exit 1
  cp "$W/init.q" "$d/" || exit 1
done
cp "$W/init.q" "$T/missing/qstats/" || exit 1
echo "'decoy" > "$T/qh_decoy/src/load.q" || exit 1
echo "'boom" >> "$T/broken/qstats/src/special.q" || exit 1
echo "'boom" >> "$T/broken sp/qstats/src/special.q" || exit 1
cp "$W/tests/packaging/use_smoke.q" "$T/use_smoke.q" || exit 1
cp "$W/tests/packaging/smoke.q" "$T/smoke.q" || exit 1

echo "== PeachQ module entry"
check_exact "use\`qstats loads quietly and exports all namespaces" "$T/other" "USE SMOKE OK" \
  env QPATH="$T/mod" "$PQ" "$T/use_smoke.q"

cat <<'EOF' > "$T/unset_use.q"
.t.qs:use`qstats;
{
  st:raze system "sh -c 'printf %s ${QSTATS_QUIET+SET}:${QSTATS_QUIET-UNSET}'";
  ok:st~":UNSET";
  -1 $[ok;"UNSET OK";"UNSET FAIL ",st];
  exit $[ok;0;1];
 }[];
EOF
check_exact "use\`qstats leaves unset QSTATS_QUIET unset in OS environ" "$T/other" "UNSET OK" \
  env QPATH="$T/mod" "$PQ" "$T/unset_use.q"

check_exact "use\`qstats ignores QSTATS_QUIET=0 during load and restores it" "$T/other" "USE SMOKE OK" \
  env QSTATS_QUIET=0 QPATH="$T/mod" "$PQ" "$T/use_smoke.q"

check_exact "use\`qstats preserves pre-existing QSTATS_QUIET=yes" "$T/other" "USE SMOKE OK" \
  env QSTATS_QUIET=yes QPATH="$T/mod" "$PQ" "$T/use_smoke.q"

check_exact "use\`qstats works with space in QPATH and preserves cwd" "$T/other" "USE SMOKE OK" \
  env QPATH="$T/mod sp" "$PQ" "$T/use_smoke.q"

check_exact "use\`qstats works with space in QPATH from trailing-space cwd and preserves cwd" "$T/trail " "USE SMOKE OK" \
  env QPATH="$T/mod sp" "$PQ" "$T/use_smoke.q"
pq_ghost=OK; if [ -e "$T/trail" ]; then pq_ghost="FAIL ghost=$T/trail exists"; rm -rf "$T/trail"; fi
check_val "use\`qstats from trailing-space cwd creates no ghost directory" "^OK$" "$pq_ghost"

# Trailing-space QPATH entries fail inside PeachQ 0.94's .Q.i.load before init.q
# runs because `system "l .../trail /..."` strips ` /...` as a comment; direct
# CLI loading reaches init.q and exercises its trailing-space guard.
init_trail_out=$(cd "$T/other" && "$PQ" "$T/trail /qstats/init.q" </dev/null 2>&1); init_trail_rc=$?
init_trail_ghost=0; if [ -e "$T/trail" ]; then init_trail_ghost=1; rm -rf "$T/trail"; fi
init_trail_ok="FAIL rc=$init_trail_rc ghost=$init_trail_ghost $(printf '%s\n' "$init_trail_out" | head -n 1)"
[ "$init_trail_rc" -ne 0 ] && [ "$init_trail_ghost" -eq 0 ] && printf '%s\n' "$init_trail_out" | grep -Fq 'trailing space in path' && init_trail_ok=OK
check_val "PeachQ init.q direct CLI rejects trailing-space path without creating ghost directory" "^OK$" "$init_trail_ok"

check_exact "use\`qstats resolves from multi-entry QPATH" "$T/other" "USE SMOKE OK" \
  env QPATH="$T/other:$T/mod" "$PQ" "$T/use_smoke.q"

cat <<'EOF' > "$T/broken_use.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[value;"use`qstats";{x}];
ok:(r~"boom") and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET);
-1 $[ok;"RESTORED OK";"RESTORED FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "use\`qstats failing module surfaces error and restores cwd and QSTATS_QUIET" "$T/other" "RESTORED OK" \
  env QSTATS_QUIET=0 QPATH="$T/broken" "$PQ" "$T/broken_use.q"

check_exact "use\`qstats failing module under space QPATH surfaces error without mutating cwd or QSTATS_QUIET" "$T/other" "RESTORED OK" \
  env QSTATS_QUIET=0 QPATH="$T/broken sp" "$PQ" "$T/broken_use.q"

cat <<'EOF' > "$T/missing_use.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[value;"use`qstats";{x}];
ok:(r like "*src/load.q. OS reports: No such file or directory*") and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET);
-1 $[ok;"MISSING OK";"MISSING FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "use\`qstats with missing src/load.q fails cleanly without loading QHOME decoy" "$T/other" "MISSING OK" \
  env QHOME="$T/qh_decoy" QSTATS_QUIET=0 QPATH="$T/missing" "$PQ" "$T/missing_use.q"

cat <<'EOF' > "$T/tab_use.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[value;"use`qstats";{x}];
ok:(0<count r ss "mod\ttab") and (r like "* (control whitespace in path)") and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET);
-1 $[ok;"TAB OK";"TAB FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "use\`qstats rejects tab in QPATH and preserves cwd and QSTATS_QUIET" "$T/other" "TAB OK" \
  env QSTATS_QUIET=0 QPATH="$tab_mod" "$PQ" "$T/tab_use.q"

check_exact "use\`qstats from caller cwd with tab succeeds with space-free QPATH" "$tab_cwd" "USE SMOKE OK" \
  env QPATH="$T/mod" "$PQ" "$T/use_smoke.q"

check_exact "use\`qstats from caller cwd with tab succeeds with space-containing QPATH and preserves cwd" "$tab_cwd" "USE SMOKE OK" \
  env QSTATS_QUIET=0 QPATH="$T/mod sp" "$PQ" "$T/use_smoke.q"

cat <<'EOF' > "$T/pq_mod_sub.q"
.t.cwd:system "cd";
.t.ns0:key `;
system "d .m.qstats";
system "l ",getenv `QSTATS_INIT;
system "d .";
{
  ns:`la`special`dist`desc`htest`lm`diag`opt`model`mle;
  ok:all (
    99h=type .m.qstats.export;
    (key .m.qstats.export)~ns;
    (asc key `.m.qstats)~asc ``export;
    all {[k] .m.qstats.export[k]~value ` sv `,k} each ns;
    (all .t.ns0 in key `) and (`m in key `) and (asc (key `) except .t.ns0,`m`t)~asc ns;
    not (`$"_qstats_quiet") in key `.Q;
    (enlist "0")~getenv `QSTATS_QUIET;
    .t.cwd~system "cd"
  );
  -1 $[ok;"MOD SUB OK";"MOD SUB FAIL"];
  exit $[ok;0;1];
 }[];
EOF
check_exact "PeachQ init.q inside .m.qstats exports all ten namespaces cleanly without banner" "$T/other" "MOD SUB OK" \
  env QSTATS_QUIET=0 QSTATS_INIT="$T/mod/qstats/init.q" "$PQ" "$T/pq_mod_sub.q"

echo "== PeachQ src/load.q quiet load"
printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l %s/mod/qstats/src/load.q\n\\l %s\n' "$T" "$T/smoke.q" > "$T/pq_load.q"
check_exact "PeachQ src/load.q from unrelated dir with QSTATS_QUIET=1 prints no banner" "$T/other" "SMOKE OK" \
  env QSTATS_QUIET=1 "$PQ" "$T/pq_load.q"
check_exact "PeachQ src/load.q with QSTATS_QUIET=yes prints no banner" "$T/other" "SMOKE OK" \
  env QSTATS_QUIET=yes "$PQ" "$T/pq_load.q"
check_exact "PeachQ src/load.q with QSTATS_QUIET=00 prints no banner" "$T/other" "SMOKE OK" \
  env QSTATS_QUIET=00 "$PQ" "$T/pq_load.q"

pq_q0_out=$(cd "$T/other" && env QSTATS_QUIET=0 "$PQ" "$T/pq_load.q" </dev/null 2>&1); pq_q0_rc=$?
pq_q0_ok="FAIL rc=$pq_q0_rc"
[ "$pq_q0_rc" -eq 0 ] && printf '%s\n' "$pq_q0_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$pq_q0_out" | tail -n 1 | grep -Eq '^SMOKE OK$' && pq_q0_ok=OK
check_val "PeachQ src/load.q with QSTATS_QUIET=0 prints banner" "^OK$" "$pq_q0_ok"

pq_qe_out=$(cd "$T/other" && env QSTATS_QUIET="" "$PQ" "$T/pq_load.q" </dev/null 2>&1); pq_qe_rc=$?
pq_qe_ok="FAIL rc=$pq_qe_rc"
[ "$pq_qe_rc" -eq 0 ] && printf '%s\n' "$pq_qe_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$pq_qe_out" | tail -n 1 | grep -Eq '^SMOKE OK$' && pq_qe_ok=OK
check_val "PeachQ src/load.q with QSTATS_QUIET='' prints banner" "^OK$" "$pq_qe_ok"

cat <<'EOF' > "$T/pq_metrics.q"
system "d .metrics";
system "l ",getenv `QSTATS_LOAD;
system "d .";
-1 $[1e-6>abs 0.5-.dist.pnorm[0f;0f;1f];"METRICS OK";"METRICS FAIL"];
exit 0;
EOF
pq_met_out=$(cd "$T/other" && env QSTATS_LOAD="$T/mod/qstats/src/load.q" "$PQ" "$T/pq_metrics.q" </dev/null 2>&1); pq_met_rc=$?
pq_met_ok="FAIL rc=$pq_met_rc"
[ "$pq_met_rc" -eq 0 ] && printf '%s\n' "$pq_met_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$pq_met_out" | tail -n 1 | grep -Eq '^METRICS OK$' && pq_met_ok=OK
check_val "PeachQ src/load.q inside non-.m namespace (.metrics) still prints banner" "^OK$" "$pq_met_ok"

printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l %s/mod sp/qstats/src/load.q\n\\l %s\n' "$T" "$T/smoke.q" > "$T/pq_load_sp.q"
check_exact "PeachQ src/load.q from space path with trailing-space cwd preserves cwd" "$T/trail " "SMOKE OK" \
  env QSTATS_QUIET=1 "$PQ" "$T/pq_load_sp.q"
pq_load_ghost=OK; if [ -e "$T/trail" ]; then pq_load_ghost="FAIL ghost=$T/trail exists"; rm -rf "$T/trail"; fi
check_val "PeachQ src/load.q from trailing-space cwd creates no ghost directory" "^OK$" "$pq_load_ghost"

load_trail_out=$(cd "$T/other" && "$PQ" "$T/trail /qstats/src/load.q" </dev/null 2>&1); load_trail_rc=$?
load_trail_ghost=0; if [ -e "$T/trail" ]; then load_trail_ghost=1; rm -rf "$T/trail"; fi
load_trail_ok="FAIL rc=$load_trail_rc ghost=$load_trail_ghost $(printf '%s\n' "$load_trail_out" | head -n 1)"
[ "$load_trail_rc" -ne 0 ] && [ "$load_trail_ghost" -eq 0 ] && printf '%s\n' "$load_trail_out" | grep -Fq 'trailing space in path' && load_trail_ok=OK
check_val "PeachQ src/load.q direct CLI rejects trailing-space path without creating ghost directory" "^OK$" "$load_trail_ok"

banner_out=$(cd "$T/other" && "$PQ" "$T/pq_load.q" </dev/null 2>&1); banner_rc=$?
banner_ok="FAIL rc=$banner_rc"
[ "$banner_rc" -eq 0 ] && printf '%s\n' "$banner_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$banner_out" | tail -n 1 | grep -Eq '^SMOKE OK$' && banner_ok=OK
check_val "PeachQ src/load.q from unrelated dir without QSTATS_QUIET prints banner" "^OK$" "$banner_ok"

echo "PEACHQ PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
