#!/bin/sh
# PeachQ packaging tests: `use`qstats` module entry, quiet load (QSTATS_QUIET),
# path-with-space handling, and error restoration on PeachQ >= 0.94.
# Usage: PEACHQ_Q=/path/to/q sh tests/packaging/run_peachq.sh
set -u
unset CDPATH QSTATS_QUIET QPATH
PQ=${PEACHQ_Q:-${QCMD:-}}
: "${PQ:?set PEACHQ_Q or QCMD to the PeachQ q binary}"
case $PQ in
  */*) ;;
  *) _pq=$(command -v -- "$PQ" 2>/dev/null) && case $_pq in */*) PQ=$_pq ;; esac ;;
esac
case $PQ in
  /*) ;;
  */*)
    _pq_dir=$(cd "$(dirname "./$PQ")" && pwd -P) || exit 1
    _pq_base=$(basename "./$PQ") || exit 1
    PQ="${_pq_dir%/}/$_pq_base"
    ;;
esac
W=$(cd "$(dirname "$0")/../.." && pwd -P) || exit 1
T=$(mktemp -d) && T=$(cd "$T" && pwd -P) || exit 1
case $T in
  *[[:space:]]*)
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
  else fail=$((fail+1)); echo "  FAIL: $nm (rc=$rc)"; printf '%s\n' "${out%x}" | head -8 | sed 's/^/        /'; fi
}
check_val(){
  nm=$1; want=$2; val=$3
  if printf '%s\n' "$val" | grep -q -- "$want"; then pass=$((pass+1)); echo "  PASS: $nm"
  else fail=$((fail+1)); echo "  FAIL: $nm"; printf '%s\n' "$val" | head -8 | sed 's/^/        /'; fi
}

tab_mod=$(printf '%s/mod\ttab' "$T")
tab_cwd=$(printf '%s/caller\ttab' "$T")
mkdir -p "$T/mod/qstats" "$T/mod sp/qstats" "$tab_mod/qstats" \
  "$T/broken/qstats" "$T/broken sp/qstats" "$T/missing/qstats" "$T/other" "$T/trail " "$tab_cwd" || exit 1
for d in "$T/mod/qstats" "$T/mod sp/qstats" "$tab_mod/qstats" "$T/broken/qstats" "$T/broken sp/qstats"; do
  cp -R "$W/src" "$d/" || exit 1
  cp "$W/init.q" "$d/" || exit 1
done
cp "$W/init.q" "$T/missing/qstats/" || exit 1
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
pq_ghost=OK; [ -e "$T/trail" ] && pq_ghost="FAIL ghost=$T/trail exists"
check_val "use\`qstats from trailing-space cwd creates no ghost directory" "^OK$" "$pq_ghost"

# Trailing-space QPATH entries (e.g. "$T/mod_trail ") fail inside PeachQ 0.94's
# built-in .Q.i.load before init.q runs because `system "l .../mod_trail /qstats/init.q"`
# strips ` /...` as an inline comment; init.q's trailing-space `/.` guard is tested on kdb+ in run.sh.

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

check_exact "use\`qstats failing module under space QPATH surfaces error and restores cwd and QSTATS_QUIET" "$T/other" "RESTORED OK" \
  env QSTATS_QUIET=0 QPATH="$T/broken sp" "$PQ" "$T/broken_use.q"

cat <<'EOF' > "$T/missing_use.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[value;"use`qstats";{x}];
ok:(r like "*src/load.q. OS reports: No such file or directory*") and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET);
-1 $[ok;"MISSING OK";"MISSING FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "use\`qstats with missing src/load.q fails cleanly and restores QSTATS_QUIET" "$T/other" "MISSING OK" \
  env QSTATS_QUIET=0 QPATH="$T/missing" "$PQ" "$T/missing_use.q"

cat <<'EOF' > "$T/tab_use.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[value;"use`qstats";{x}];
ok:(r like "*control whitespace in path)") and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET);
-1 $[ok;"TAB OK";"TAB FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "use\`qstats rejects tab in QPATH and preserves cwd and QSTATS_QUIET" "$T/other" "TAB OK" \
  env QSTATS_QUIET=0 QPATH="$tab_mod" "$PQ" "$T/tab_use.q"

check_exact "use\`qstats from caller cwd with tab succeeds with space-free QPATH" "$tab_cwd" "USE SMOKE OK" \
  env QPATH="$T/mod" "$PQ" "$T/use_smoke.q"

check_exact "use\`qstats from caller cwd with tab succeeds with space-containing QPATH and preserves cwd" "$tab_cwd" "USE SMOKE OK" \
  env QSTATS_QUIET=0 QPATH="$T/mod sp" "$PQ" "$T/use_smoke.q"

echo "== PeachQ src/load.q quiet load"
printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l %s/mod/qstats/src/load.q\n\\l %s\n' "$T" "$T/smoke.q" > "$T/pq_load.q"
check_exact "PeachQ src/load.q from unrelated dir with QSTATS_QUIET=1 prints no banner" "$T/other" "SMOKE OK" \
  env QSTATS_QUIET=1 "$PQ" "$T/pq_load.q"

printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l %s/mod sp/qstats/src/load.q\n\\l %s\n' "$T" "$T/smoke.q" > "$T/pq_load_sp.q"
check_exact "PeachQ src/load.q from space path with trailing-space cwd preserves cwd" "$T/trail " "SMOKE OK" \
  env QSTATS_QUIET=1 "$PQ" "$T/pq_load_sp.q"
pq_load_ghost=OK; [ -e "$T/trail" ] && pq_load_ghost="FAIL ghost=$T/trail exists"
check_val "PeachQ src/load.q from trailing-space cwd creates no ghost directory" "^OK$" "$pq_load_ghost"

banner_out=$(cd "$T/other" && "$PQ" "$T/pq_load.q" </dev/null 2>&1); banner_rc=$?
banner_ok="FAIL rc=$banner_rc"
[ "$banner_rc" -eq 0 ] && printf '%s\n' "$banner_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$banner_out" | tail -1 | grep -Eq '^SMOKE OK$' && banner_ok=OK
check_val "PeachQ src/load.q from unrelated dir without QSTATS_QUIET prints banner" "^OK$" "$banner_ok"

echo "PEACHQ PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
