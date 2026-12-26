#!/bin/sh
# PeachQ packaging tests: `use`qstats` module entry, quiet load (QSTATS_QUIET),
# path-with-space handling, and error restoration on PeachQ >= 0.94.
# Usage: PEACHQ_Q=/path/to/q sh tests/packaging/run_peachq.sh
set -u
unset CDPATH
PQ=${PEACHQ_Q:-${QCMD:-}}
: "${PQ:?set PEACHQ_Q or QCMD to the PeachQ q binary}"
W=$(cd "$(dirname "$0")/../.." && pwd -P) || exit 1
T=$(mktemp -d) && T=$(cd "$T" && pwd -P) || exit 1
case $T in
  *" "*|*"	"*)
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

mkdir -p "$T/mod/qstats" "$T/mod sp/qstats" "$T/broken/qstats" "$T/missing/qstats" "$T/other"
for d in "$T/mod/qstats" "$T/mod sp/qstats" "$T/broken/qstats"; do
  cp -R "$W/src" "$d/"
  [ -f "$W/init.q" ] && cp "$W/init.q" "$d/"
done
[ -f "$W/init.q" ] && cp "$W/init.q" "$T/missing/qstats/"
echo "'boom" >> "$T/broken/qstats/src/special.q"
cp "$W/tests/packaging/use_smoke.q" "$T/use_smoke.q"

echo "== PeachQ module entry"
check_exact "use\`qstats loads quietly and exports all namespaces" "$T/other" "USE SMOKE OK" \
  env -u QSTATS_QUIET QPATH="$T/mod" "$PQ" "$T/use_smoke.q"

check_exact "use\`qstats ignores QSTATS_QUIET=0 during load and restores it" "$T/other" "USE SMOKE OK" \
  env QSTATS_QUIET=0 QPATH="$T/mod" "$PQ" "$T/use_smoke.q"

check_exact "use\`qstats works with space in QPATH and preserves cwd" "$T/other" "USE SMOKE OK" \
  env -u QSTATS_QUIET QPATH="$T/mod sp" "$PQ" "$T/use_smoke.q"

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

cat <<'EOF' > "$T/missing_use.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[value;"use`qstats";{x}];
ok:(r like "*No such file or directory*") and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET);
-1 $[ok;"MISSING OK";"MISSING FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "use\`qstats with missing src/load.q fails cleanly and restores QSTATS_QUIET" "$T/other" "MISSING OK" \
  env QSTATS_QUIET=0 QPATH="$T/missing" "$PQ" "$T/missing_use.q"

echo "== PeachQ src/load.q quiet load"
cat <<'EOF' > "$T/pq_load.q"
\l src/load.q
-1 $[(abs 0.5-.dist.pnorm[0f;0f;1f])<1e-6;"LOAD OK";"LOAD FAIL"];
exit 0;
EOF
check_exact "PeachQ src/load.q with QSTATS_QUIET=1 prints no banner" "$T/mod/qstats" "LOAD OK" \
  env QSTATS_QUIET=1 "$PQ" "$T/pq_load.q"

banner_out=$(cd "$T/mod/qstats" && env -u QSTATS_QUIET "$PQ" "$T/pq_load.q" </dev/null 2>&1); banner_rc=$?
banner_ok="FAIL rc=$banner_rc"
[ "$banner_rc" -eq 0 ] && printf '%s\n' "$banner_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$banner_out" | grep -Fq "LOAD OK" && banner_ok=OK
check_val "PeachQ src/load.q without QSTATS_QUIET prints banner" "^OK$" "$banner_ok"

echo "PEACHQ PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
