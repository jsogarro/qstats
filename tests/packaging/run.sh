#!/bin/sh
# Packaging tests: qstats loads from any working directory, from a vendored path,
# through QHOME, and as the single-file bundle. Run inside the kdb-l64 image:
#   docker-gate docker run --rm --platform linux/amd64 \
#     -v "$HOME/q":/opt/kdb:ro -v "$HOME/q/kc-linux.lic":/opt/kdb/kc.lic:ro \
#     -v "$PWD":/work:ro -e QHOME=/opt/kdb -e QLIC=/opt/kdb \
#     --entrypoint sh kdb-l64 /work/tests/packaging/run.sh
# A scenario passes only when its marker is printed, so a q that fails to start
# or to load cannot pass. Everything is copied to a temp dir; the repo is not written.
set -u
W=$(cd "$(dirname "$0")/../.." && pwd)
T=$(mktemp -d)
pass=0; fail=0

# check <name> <cwd> <marker> <command...>
check(){
  nm=$1; dir=$2; want=$3; shift 3
  out=$(cd "$dir" && "$@" </dev/null 2>&1)
  if printf '%s\n' "$out" | grep -q -- "$want"; then pass=$((pass+1)); echo "  PASS: $nm"
  else fail=$((fail+1)); echo "  FAIL: $nm"; printf '%s\n' "$out" | head -6 | sed 's/^/        /'; fi
}
# main <file> <path>: a consumer script that loads <path>, then the smoke check
main(){ printf '.t.cwd:system "cd";\n\\l %s\n\\l %s\n' "$2" "$T/smoke.q" > "$1"; }

mkdir -p "$T/repo" "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/qh/qstats" "$T/other" "$T/broken" "$T/b"
cp "$W/tests/packaging/smoke.q" "$T/smoke.q"
cp -R "$W/src" "$W/tests" "$T/repo/"
for d in "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/qh/qstats" "$T/broken"; do cp -R "$W/src" "$d/"; done
cp "$QHOME/q.k" "$T/qh/"
echo "'boom" >> "$T/broken/src/special.q"
# same-named files directly under QHOME must not shadow the modules
echo "'decoy" > "$T/qh/linalg.q"; echo "'decoy" > "$T/qh/tests.q"

echo "== loader"
main "$T/in.q" src/load.q
check "in-repo: load src/load.q from the repo root" "$T/repo" "SMOKE OK" q "$T/in.q" -q
printf '.t.cwd:"%s";\n\\l %s\n' "$T/repo" "$T/smoke.q" > "$T/stdin.q"
check "in-repo: q src/load.q on the command line" "$T/repo" "SMOKE OK" sh -c "q src/load.q -q <'$T/stdin.q'"
main "$T/proj/main.q" lib/qstats/src/load.q
check "vendored: relative path from the consumer root" "$T/proj" "SMOKE OK" q main.q -q
main "$T/abs.q" "$T/proj/lib/qstats/src/load.q"
check "vendored: absolute path from /" / "SMOKE OK" q "$T/abs.q" -q
main "$T/qh.q" qstats/src/load.q
check "QHOME: load qstats/src/load.q from an unrelated directory" "$T/other" "SMOKE OK" env QHOME="$T/qh" q "$T/qh.q" -q
printf '.t.cwd:system "cd";\n{system "l lib/qstats/src/load.q"}[];\n\\l %s\n' "$T/smoke.q" > "$T/proj/fn.q"
check "vendored: loaded from inside a function" "$T/proj" "SMOKE OK" q fn.q -q
check "space in path: in-repo load" "$T/sp ace/lib/qstats" "SMOKE OK" q "$T/in.q" -q
cp "$T/proj/main.q" "$T/sp ace/main.q"
check "space in path: vendored, relative path" "$T/sp ace" "SMOKE OK" q main.q -q
printf '.t.cwd:system "cd";\nr:@[system;"l %s/broken/src/load.q";{x}];\n-1 $[(r~"boom") and .t.cwd~system "cd";"RESTORED OK";"RESTORED FAIL ",-3!r];\nexit 0;\n' "$T" > "$T/broken.q"
check "failing module: error surfaces and the working directory is restored" "$T/other" "RESTORED OK" q "$T/broken.q" -q

printf '.t.cwd:system "cd";\nvalue "\\n" sv read0 `:src/load.q;\n\\l %s\n' "$T/smoke.q" > "$T/text.q"
check "no file path recorded (loader evaluated from text): loads from src/ under the working directory" "$T/repo" "SMOKE OK" q "$T/text.q" -q

rm -rf "$T"
echo "PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
