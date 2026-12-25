#!/bin/sh
# Packaging tests: qstats loads from any working directory, from a vendored path,
# through QHOME, and as the single-file bundle. Needs kdb+ 4.1 (q on PATH, QHOME
# set, a licence) and sha256sum:
#   sh tests/packaging/run.sh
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

mkdir -p "$T/repo" "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/trail " "$T/nosrc" "$T/qh/qstats" "$T/other" "$T/broken" "$T/b"
cp "$W/tests/packaging/smoke.q" "$T/smoke.q"
cp -R "$W/src" "$W/tests" "$W/scripts" "$W/CHANGELOG.md" "$W/LICENSE" "$T/repo/"
for d in "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/trail " "$T/qh/qstats" "$T/broken"; do cp -R "$W/src" "$d/"; done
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
printf '.t.cwd:system "cd";\nr:@[value;"\\n" sv read0 hsym `$"%s/repo/src/load.q";{x}];\n-1 $[(r like "src*") and (.t.cwd~system "cd") and ()~key `:src;"NOSRC OK";"NOSRC FAIL ",-3!r];\nexit 0;\n' "$T" > "$T/nosrc.q"
check "no file path recorded in empty dir: fails with src error, does not create src/, preserves cwd" "$T/nosrc" "NOSRC OK" env QHOME="$T/qh" q "$T/nosrc.q" -q
nosrc_dir=OK; [ -e "$T/nosrc/src" ] && nosrc_dir=CREATED
check "no file path recorded in empty dir: src/ not created on disk" / "^OK$" echo "$nosrc_dir"
check "trailing space in path: in-repo load" "$T/trail " "SMOKE OK" q "$T/in.q" -q
ghost=OK; [ -e "$T/trail" ] && ghost=CREATED
check "trailing space in path: no ghost directory created" / "^OK$" echo "$ghost"
printf '.t.cwd:system "cd";\n\\l src/load.q\n.dist.pnorm:{[x;m;s] 0n};\n\\l %s\n' "$T/smoke.q" > "$T/nan.q"
nan_out=$(cd "$T/repo" && q "$T/nan.q" -q </dev/null 2>&1); nan_rc=$?
nan_last=$(printf '%s\n' "$nan_out" | tail -1)
check "smoke.q rejects NaN with exit 1 and SMOKE FAIL" / "^rc=1 SMOKE FAIL$" echo "rc=$nan_rc $nan_last"

echo "== bundle"
v=$(sed -n 's/^## \[\([0-9.]*\)\].*/\1/p' "$T/repo/CHANGELOG.md" | head -1)
check "build_bundle.sh $v builds dist/qstats.q" "$T/repo" "^built dist/qstats.q" sh scripts/build_bundle.sh "$v"
check "first line names the version" "$T/repo" "^/ qstats $v " head -1 dist/qstats.q
check "checksum file verifies" "$T/repo/dist" "qstats.q: OK" sha256sum -c qstats.q.sha256
want_notes=$(sed -n "/^## \[$v\]/,/^## \[/p" "$T/repo/CHANGELOG.md" | grep -v '^## \[')
notes=NOTES-DIFFER; [ -n "$want_notes" ] && [ "$want_notes" = "$(cat "$T/repo/dist/release-notes.md" 2>/dev/null)" ] && notes=NOTES-OK
check "release notes are the [$v] section of CHANGELOG.md" / "^NOTES-OK$" echo "$notes"
(cd "$T/repo" && sh scripts/build_bundle.sh 9.9.9 >"$T/rej.out" 2>&1); rc=$?
check "build_bundle.sh exits 1 for a version missing from CHANGELOG.md" / "^rc=1 CHANGELOG.md has no \[9.9.9\] section" echo "rc=$rc $(cat "$T/rej.out")"
cp "$T/repo/dist/qstats.q" "$T/b/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/qh/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/sp ace/lib/" 2>/dev/null
main "$T/b_abs.q" "$T/b/qstats.q"
check "bundle: absolute path from /" / "SMOKE OK" q "$T/b_abs.q" -q
main "$T/b_qh.q" qstats.q
check "bundle: QHOME, load qstats.q from an unrelated directory" "$T/other" "SMOKE OK" env QHOME="$T/qh" q "$T/b_qh.q" -q
main "$T/sp ace/b.q" lib/qstats.q
check "bundle: relative path, space in the working directory" "$T/sp ace" "SMOKE OK" q b.q -q

echo "== full suite"
src_line=$(cd "$T/repo" && q tests/run_all.q -q </dev/null 2>&1 | grep 'RESULTS:')
mv "$T/repo/src" "$T/repo/src.hidden"
bun_line=$(cd "$T/repo" && QSTATS_LIB="$T/b/qstats.q" q tests/run_all.q -q </dev/null 2>&1 | grep 'RESULTS:')
sp_out=$(cd "$T/repo" && QSTATS_LIB="$T/sp ace/lib/qstats.q" q tests/run_all.q -q </dev/null 2>&1); sp_rc=$?
sp_line=$(printf '%s\n' "$sp_out" | grep 'RESULTS:')
check "suite passes from src/:$src_line" / "passed, 0 failed" echo "$src_line"
check "suite passes against the bundle with src/ hidden:$bun_line" / "passed, 0 failed" echo "$bun_line"
check "suite passes when QSTATS_LIB path contains a space:$sp_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$sp_rc $sp_line"
same=DIFFERENT; [ -n "$src_line" ] && [ "$src_line" = "$bun_line" ] && [ "$src_line" = "$sp_line" ] && same=SAME
check "bundle and src/ run the same tests" / "^SAME$" echo "$same"

rm -rf "$T"
echo "PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
