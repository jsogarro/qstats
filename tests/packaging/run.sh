#!/bin/sh
# Packaging tests: qstats loads from any working directory, from a vendored path,
# through QHOME, and as the single-file bundle. Needs kdb+ 4.1 (q on PATH, QHOME
# set, a licence) and sha256sum or shasum:
#   sh tests/packaging/run.sh
# A scenario passes only when its command exits 0 and prints its marker, so a q
# that fails to start or to load cannot pass. Everything is copied to a temp dir;
# the repo is not written.
set -u
unset CDPATH
: "${QHOME:?set QHOME to your q home directory}"
W=$(cd "$(dirname "$0")/../.." && pwd)
case ${TMPDIR:-/tmp} in
  *" "*|*"	"*) T=$(TMPDIR=/tmp mktemp -d) ;;
  *)           T=$(mktemp -d) ;;
esac
[ -n "$T" ] && [ -d "$T" ] || exit 1
T=$(cd "$T" && pwd)
D711=""
trap 'rm -rf "$T"; [ -n "$D711" ] && rm -rf "$D711"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP
trap 'exit 141' PIPE
pass=0; fail=0

# check <name> <cwd> <marker> <command...>
check(){
  nm=$1; dir=$2; want=$3; shift 3
  out=$(cd "$dir" && "$@" </dev/null 2>&1); rc=$?
  if [ "$rc" -eq 0 ] && printf '%s\n' "$out" | grep -q -- "$want"; then pass=$((pass+1)); echo "  PASS: $nm"
  else fail=$((fail+1)); echo "  FAIL: $nm (rc=$rc)"; printf '%s\n' "$out" | head -6 | sed 's/^/        /'; fi
}
# check_exact <name> <cwd> <exact-line> <command...>
check_exact(){
  nm=$1; dir=$2; want=$3; shift 3
  out=$(cd "$dir" && { "$@" </dev/null 2>&1; r=$?; printf x; exit "$r"; }); rc=$?
  want_x=$(printf '%s\nx' "$want")
  if [ "$rc" -eq 0 ] && [ "$out" = "$want_x" ]; then pass=$((pass+1)); echo "  PASS: $nm"
  else fail=$((fail+1)); echo "  FAIL: $nm (rc=$rc)"; printf '%s\n' "${out%x}" | head -6 | sed 's/^/        /'; fi
}
verify_sha256(){
  if command -v sha256sum >/dev/null 2>&1; then sha256sum -c "$1"
  else shasum -a 256 -c "$1"; fi
}
no_tmp_dirs(){
  for _p in "$1"/.stage.* "$1"/.lock; do [ ! -e "$_p" ] || return 1; done
}
run_with_stdin(){ inp=$1; shift; "$@" < "$inp"; }
run_qhome_no_qlic(){ (unset QLIC; env QHOME="$1" QLIC="${QLIC:-$QHOME}" q "$2" -q); }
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
check "in-repo: q src/load.q on the command line" "$T/repo" "SMOKE OK" run_with_stdin "$T/stdin.q" q src/load.q -q
main "$T/proj/main.q" lib/qstats/src/load.q
check "vendored: relative path from the consumer root" "$T/proj" "SMOKE OK" q main.q -q
main "$T/abs.q" "$T/proj/lib/qstats/src/load.q"
check "vendored: absolute path from /" / "SMOKE OK" q "$T/abs.q" -q
main "$T/qh.q" qstats/src/load.q
check "QHOME: load qstats/src/load.q from an unrelated directory" "$T/other" "SMOKE OK" env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" q "$T/qh.q" -q
if [ -f "$QHOME/kc.lic" ] || [ -f "$QHOME/k4.lic" ]; then
  check "QHOME: works with QLIC unset when license lives in original QHOME" "$T/other" "SMOKE OK" run_qhome_no_qlic "$T/qh" "$T/qh.q"
fi
printf '.t.cwd:system "cd";\n{system "l lib/qstats/src/load.q"}[];\n\\l %s\n' "$T/smoke.q" > "$T/proj/fn.q"
check "vendored: loaded from inside a function" "$T/proj" "SMOKE OK" q fn.q -q
check "space in path: in-repo load" "$T/sp ace/lib/qstats" "SMOKE OK" q "$T/in.q" -q
cp "$T/proj/main.q" "$T/sp ace/main.q"
check "space in path: vendored, relative path" "$T/sp ace" "SMOKE OK" q main.q -q
printf '.t.cwd:system "cd";\nr:@[system;"l %s/broken/src/load.q";{x}];\n-1 $[(r~"boom") and .t.cwd~system "cd";"RESTORED OK";"RESTORED FAIL ",-3!r];\nexit 0;\n' "$T" > "$T/broken.q"
check "failing module: error surfaces and the working directory is restored" "$T/other" "RESTORED OK" q "$T/broken.q" -q

printf '.t.cwd:system "cd";\nvalue "\\n" sv read0 `:src/load.q;\n\\l %s\n' "$T/smoke.q" > "$T/text.q"
check "no file path recorded (loader evaluated from text): loads from src/ under the working directory" "$T/repo" "SMOKE OK" q "$T/text.q" -q
cat <<'EOF' > "$T/nosrc.q"
.t.cwd:system "cd";
r:@[value;"\n" sv read0 hsym `$getenv `QSTATS_LOADER;{x}];
-1 $[(r like "src*") and (.t.cwd~system "cd") and ()~key `:src;"NOSRC OK";"NOSRC FAIL ",-3!r];
exit 0;
EOF
check "no file path recorded in empty dir: fails with src error, does not create src/, preserves cwd" "$T/nosrc" "NOSRC OK" env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" QSTATS_LOADER="$T/repo/src/load.q" q "$T/nosrc.q" -q
nosrc_dir=OK; [ -e "$T/nosrc/src" ] && nosrc_dir=CREATED
check "no file path recorded in empty dir: src/ not created on disk" / "^OK$" echo "$nosrc_dir"
check "trailing space in path: in-repo load" "$T/trail " "SMOKE OK" q "$T/in.q" -q
ghost=OK; [ -e "$T/trail" ] && ghost=CREATED
check "trailing space in path: no ghost directory created" / "^OK$" echo "$ghost"

mkdir -p "$T/missing_mod/src"
cp "$W/src/"*.q "$T/missing_mod/src/"
rm "$T/missing_mod/src/tests.q"
main "$T/miss_mod.q" "$T/missing_mod/src/load.q"
miss_mod_out=$(cd "$T/other" && env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" q "$T/miss_mod.q" -q </dev/null 2>&1); miss_mod_rc=$?
miss_mod_ok=FAIL
[ "$miss_mod_rc" -ne 0 ] && printf '%s\n' "$miss_mod_out" | grep -q 'No such file or directory' && ! printf '%s\n' "$miss_mod_out" | grep -q 'decoy' && miss_mod_ok=OK
check "missing module in src/ fails without loading QHOME decoy" / "^OK$" echo "$miss_mod_ok"

tab_dir=$(printf '%s/caller\ttab' "$T")
mkdir -p "$tab_dir" "$T/caller tab"
main "$T/tab_cwd.q" "$T/repo/src/load.q"
check "caller cwd with tab: loads src/load.q and preserves cwd" "$tab_dir" "SMOKE OK" q "$T/tab_cwd.q" -q

if [ "$(id -u)" -eq 0 ] && command -v su >/dev/null 2>&1; then
  D711=$(TMPDIR=/tmp mktemp -d)
  chmod 0755 "$D711"
  mkdir -p "$D711/src"
  cp "$W/src/"*.q "$D711/src/"
  cp "$W/tests/packaging/smoke.q" "$D711/smoke.q"
  chmod 0644 "$D711/src/"*.q "$D711/smoke.q"
  chmod 0711 "$D711/src"
  printf '.t.cwd:system "cd";\n\\l %s/src/load.q\n\\l %s/smoke.q\n' "$D711" "$D711" > "$D711/t711.q"
  chmod 0644 "$D711/t711.q"
  out711=$(su -s /bin/sh nobody -c "QHOME='$QHOME' QLIC='${QLIC:-$QHOME}' q '$D711/t711.q' -q" </dev/null 2>&1); rc711=$?
  rm -rf "$D711"
  check "traverse-only 0711 src/: loads as non-owner" / "^rc=0 .*SMOKE OK$" echo "rc=$rc711 $(printf '%s\n' "$out711" | tail -1)"
fi

printf '.t.cwd:system "cd";\n\\l src/load.q\n.dist.pnorm:{[x;m;s] 0n};\n\\l %s\n' "$T/smoke.q" > "$T/nan.q"
nan_out=$(cd "$T/repo" && q "$T/nan.q" -q </dev/null 2>&1); nan_rc=$?
nan_last=$(printf '%s\n' "$nan_out" | tail -1)
check "smoke.q rejects NaN with exit 1 and SMOKE FAIL" / "^rc=1 SMOKE FAIL$" echo "rc=$nan_rc $nan_last"

echo "== bundle"
v=$(sed -n 's/^## \[\([0-9][^]]*\)\].*/\1/p' "$T/repo/CHANGELOG.md" | head -1)
check "build_bundle.sh $v builds dist/qstats.q" "$T/repo" "^built dist/qstats.q" sh scripts/build_bundle.sh "$v"
first_line=$(head -1 "$T/repo/dist/qstats.q" 2>/dev/null)
ver_ok=NO
case $first_line in "/ qstats $v "*) ver_ok=OK ;; esac
check "first line names the version" / "^OK$" echo "$ver_ok"
check "checksum file verifies" "$T/repo/dist" "qstats.q: OK" verify_sha256 qstats.q.sha256
V=$v awk '
  BEGIN { h = "## [" ENVIRON["V"] "]"; p = 0 }
  /^## / { p = ($0 == h || index($0, h " ") == 1); next }
  /^\[(Unreleased|[0-9][^]]*)\]:[[:space:]]/ { p = 0; next }
  p
' "$T/repo/CHANGELOG.md" > "$T/want-notes.md"
notes=NOTES-DIFFER; [ -s "$T/want-notes.md" ] && cmp -s "$T/want-notes.md" "$T/repo/dist/release-notes.md" && notes=NOTES-OK
check "release notes are the [$v] section of CHANGELOG.md" / "^NOTES-OK$" echo "$notes"
(cd "$T/repo" && sh scripts/build_bundle.sh 9.9.9 >"$T/rej.out" 2>&1); rc=$?
check "build_bundle.sh exits 1 for a version missing from CHANGELOG.md" / "^rc=1 CHANGELOG.md has no \[9.9.9\] section" echo "rc=$rc $(cat "$T/rej.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh v1.1.0 >"$T/badver.out" 2>&1); rc=$?
check "build_bundle.sh rejects invalid version v1.1.0" / "^rc=1 invalid version: v1\.1\.0$" echo "rc=$rc $(cat "$T/badver.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh '1.1..' >"$T/wild.out" 2>&1); rc=$?
check "build_bundle.sh rejects regex wildcard version 1.1.." / "^rc=1$" echo "rc=$rc"
cp -R "$T/repo" "$T/repo_empty"
rm -rf "$T/repo_empty/dist"
awk '!done && /^## \[/ { print "## [1.2.0]"; print ""; done = 1 } { print }' "$T/repo_empty/CHANGELOG.md" > "$T/repo_empty/CHANGELOG.md.tmp" && mv "$T/repo_empty/CHANGELOG.md.tmp" "$T/repo_empty/CHANGELOG.md"
(cd "$T/repo_empty" && sh scripts/build_bundle.sh 1.2.0 >"$T/empty.out" 2>&1); rc=$?
check "build_bundle.sh rejects empty CHANGELOG.md section" / "^rc=1 CHANGELOG\.md \[1\.2\.0\] section is empty$" echo "rc=$rc $(cat "$T/empty.out")"
cp -R "$T/repo" "$T/repo_100"
rm -rf "$T/repo_100/dist"
(cd "$T/repo_100" && sh scripts/build_bundle.sh 1.0.0 >/dev/null 2>&1); rc100=$?
leak=OK
if [ "$rc100" -ne 0 ] || grep -q '^\[[^]]*\]:[[:space:]]' "$T/repo_100/dist/release-notes.md" 2>/dev/null; then leak=LEAK; fi
check "build_bundle.sh 1.0.0 omits footer link references from release-notes.md" / "^OK$" echo "$leak"
cp -R "$T/repo" "$T/repo_atom"
rm -rf "$T/repo_atom/dist" && mkdir -p "$T/repo_atom/dist"
printf '/ sentinel bundle\n' > "$T/repo_atom/dist/qstats.q"
rm "$T/repo_atom/LICENSE"
(cd "$T/repo_atom" && sh scripts/build_bundle.sh "$v" >/dev/null 2>&1); rcatom=$?
atom=CORRUPT
[ "$rcatom" -ne 0 ] && [ "$(cat "$T/repo_atom/dist/qstats.q")" = "/ sentinel bundle" ] && [ "$(ls -A "$T/repo_atom/dist")" = "qstats.q" ] && atom=PRESERVED
check "build_bundle.sh fails atomically mid-stage without corrupting dist/qstats.q or leaving stage dir" / "^PRESERVED$" echo "$atom"
cp -R "$T/repo" "$T/repo_sig"
mkdir -p "$T/repo_sig/.git"
rm -rf "$T/repo_sig/dist" && mkdir -p "$T/repo_sig/dist"
printf '/ sentinel bundle\n' > "$T/repo_sig/dist/qstats.q"
mkdir -p "$T/sigbin"
cat <<'EOF' > "$T/sigbin/git"
#!/bin/sh
kill -TERM "$(cat "$SIG_PID_FILE")"
EOF
chmod +x "$T/sigbin/git"
cat <<'EOF' > "$T/run_sig.sh"
#!/bin/sh
echo $$ > "$SIG_PID_FILE"
exec sh scripts/build_bundle.sh "$1"
EOF
sig_out=$(cd "$T/repo_sig" && PATH="$T/sigbin:$PATH" SIG_PID_FILE="$T/sig.pid" sh "$T/run_sig.sh" "$v" 2>&1); sig_rc=$?
sig_ok=FAIL
[ "$sig_rc" -eq 143 ] && [ -z "$sig_out" ] && [ "$(cat "$T/repo_sig/dist/qstats.q")" = "/ sentinel bundle" ] && [ "$(ls -A "$T/repo_sig/dist")" = "qstats.q" ] && sig_ok=OK
check "build_bundle.sh exits 143 and cleans stage dir on SIGTERM" / "^OK$" echo "$sig_ok"
cp -R "$T/repo" "$T/repo_nonl"
rm -rf "$T/repo_nonl/dist"
tr -d '\n' < "$T/repo_nonl/LICENSE" > "$T/repo_nonl/LICENSE.tmp" && mv "$T/repo_nonl/LICENSE.tmp" "$T/repo_nonl/LICENSE"
(cd "$T/repo_nonl" && sh scripts/build_bundle.sh "$v" >/dev/null 2>&1)
main "$T/nonl.q" "$T/repo_nonl/dist/qstats.q"
check_exact "bundle built with LICENSE lacking trailing newline prints SMOKE OK" "$T/other" "SMOKE OK" q "$T/nonl.q" -q
cp -R "$T/repo" "$T/repo_cmt"
rm -rf "$T/repo_cmt/dist"
{
  printf '/ system each "l " ("load.q";"example.q")\n'
  awk 'index($0, "system each \"l \"") { print $0 " / see \"inline.q\""; next } { print }' "$T/repo_cmt/src/load.q"
} > "$T/repo_cmt/src/load.q.tmp" && mv "$T/repo_cmt/src/load.q.tmp" "$T/repo_cmt/src/load.q"
(cd "$T/repo_cmt" && sh scripts/build_bundle.sh "$v" >/dev/null 2>&1); rccmt=$?
inlined=FAIL
[ "$rccmt" -eq 0 ] && [ -s "$T/repo_cmt/dist/qstats.q" ] && ! grep -Eq '^/ ---- src/(load|example|inline)\.q$' "$T/repo_cmt/dist/qstats.q" && inlined=OK
check "build_bundle.sh ignores quoted .q names in src/load.q comments" / "^OK$" echo "$inlined"

cp -R "$T/repo" "$T/repo_cl"
rm -rf "$T/repo_cl/dist"
cat <<'EOF' > "$T/repo_cl/CHANGELOG.md"
# Changelog

## [1.1.0] - 2026-12-25

### Added
- See [hl] for details.

[hl]: https://example.com/hl

## Appendix

Do not include this appendix.

[1.1.0]: https://example.com/v1.1.0
EOF
(cd "$T/repo_cl" && sh scripts/build_bundle.sh 1.1.0 >/dev/null 2>&1); rccl=$?
cl_ok=FAIL
if [ "$rccl" -eq 0 ] && grep -q '^\[hl\]: https://example\.com/hl$' "$T/repo_cl/dist/release-notes.md" && ! grep -q 'Appendix' "$T/repo_cl/dist/release-notes.md" && ! grep -q '^\[1\.1\.0\]:' "$T/repo_cl/dist/release-notes.md"; then
  cl_ok=OK
fi
check "build_bundle.sh preserves in-section links and stops at unbracketed ## headings" / "^OK$" echo "$cl_ok"

mkdir -p "$T/fakegit"
cat <<'EOF' > "$T/fakegit/git"
#!/bin/sh
echo deadbeef
EOF
chmod +x "$T/fakegit/git"
cp -R "$T/repo" "$T/repo_nogit"
rm -rf "$T/repo_nogit/dist" "$T/repo_nogit/.git"
(cd "$T/repo_nogit" && PATH="$T/fakegit:$PATH" sh scripts/build_bundle.sh "$v" >/dev/null 2>&1); rcnogit=$?
nogit_ok=FAIL
case "$(head -1 "$T/repo_nogit/dist/qstats.q" 2>/dev/null)" in
  *"(commit unknown)"*) [ "$rcnogit" -eq 0 ] && nogit_ok=OK ;;
esac
check "build_bundle.sh stamps commit unknown when repo root has no .git" / "^OK$" echo "$nogit_ok"

cp -R "$T/repo" "$T/repo_dir"
rm -rf "$T/repo_dir/dist" && mkdir -p "$T/repo_dir/dist/release-notes.md"
printf '/ sentinel bundle\n' > "$T/repo_dir/dist/qstats.q"
(cd "$T/repo_dir" && sh scripts/build_bundle.sh "$v" >/dev/null 2>&1); rcdir=$?
dir_ok=FAIL
if [ "$rcdir" -ne 0 ] && [ ! -e "$T/repo_dir/dist/release-notes.md/release-notes.md" ] && [ "$(cat "$T/repo_dir/dist/qstats.q")" = "/ sentinel bundle" ] && no_tmp_dirs "$T/repo_dir/dist"; then
  dir_ok=OK
fi
check "build_bundle.sh fails cleanly if a dist target is a directory" / "^OK$" echo "$dir_ok"

cp -R "$T/repo" "$T/repo_conc"
rm -rf "$T/repo_conc/dist"
conc_ok=OK
for _i in 1 2 3 4 5; do
  (cd "$T/repo_conc" && sh scripts/build_bundle.sh 1.1.0 >/dev/null 2>&1) &
  p1=$!
  (cd "$T/repo_conc" && sh scripts/build_bundle.sh 1.0.0 >/dev/null 2>&1) &
  p2=$!
  wait "$p1"; r1=$?
  wait "$p2"; r2=$?
  if [ "$r1" -ne 0 ] || [ "$r2" -ne 0 ] || ! (cd "$T/repo_conc/dist" && verify_sha256 qstats.q.sha256 >/dev/null 2>&1) || ! no_tmp_dirs "$T/repo_conc/dist"; then
    conc_ok=FAIL
    break
  fi
done
check "build_bundle.sh serializes concurrent builds without corrupting checksums or leaving locks" / "^OK$" echo "$conc_ok"

cp -R "$T/repo" "$T/repo_pipe"
rm -rf "$T/repo_pipe/dist"
(cd "$T/repo_pipe" && sh scripts/build_bundle.sh "$v" 2>/dev/null | true) || true
pipe_ok=FAIL
[ -d "$T/repo_pipe/dist" ] && no_tmp_dirs "$T/repo_pipe/dist" && pipe_ok=OK
check "build_bundle.sh cleans up staging and lock dirs on SIGPIPE" / "^OK$" echo "$pipe_ok"

cp "$T/repo/dist/qstats.q" "$T/b/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/qh/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/sp ace/lib/" 2>/dev/null
main "$T/b_abs.q" "$T/b/qstats.q"
check_exact "bundle: absolute path from /" / "SMOKE OK" q "$T/b_abs.q" -q
main "$T/b_qh.q" qstats.q
check_exact "bundle: QHOME, load qstats.q from an unrelated directory" "$T/other" "SMOKE OK" env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" q "$T/b_qh.q" -q
main "$T/sp ace/b.q" lib/qstats.q
check_exact "bundle: relative path, space in the working directory" "$T/sp ace" "SMOKE OK" q b.q -q

echo "== full suite"
src_out=$(cd "$T/repo" && q tests/run_all.q -q </dev/null 2>&1); src_rc=$?
src_line=$(printf '%s\n' "$src_out" | grep 'RESULTS:' || true)
mv "$T/repo/src" "$T/repo/src.hidden"
bun_out=$(cd "$T/repo" && QSTATS_LIB="$T/b/qstats.q" q tests/run_all.q -q </dev/null 2>&1); bun_rc=$?
bun_line=$(printf '%s\n' "$bun_out" | grep 'RESULTS:' || true)
sp_out=$(cd "$T/repo" && QSTATS_LIB="$T/sp ace/lib/qstats.q" q tests/run_all.q -q </dev/null 2>&1); sp_rc=$?
sp_line=$(printf '%s\n' "$sp_out" | grep 'RESULTS:' || true)
mkdir -p "$T/repo/ lead" "$T/repo/lead" "$T/repo/:colon/sp ace"
cp "$T/b/qstats.q" "$T/repo/ lead/qstats.q"
echo "'decoy" > "$T/repo/lead/qstats.q"
cp "$T/b/qstats.q" "$T/repo/:colon/sp ace/qstats.q"
lead_out=$(cd "$T/repo" && QSTATS_LIB=" lead/qstats.q" q tests/run_all.q -q </dev/null 2>&1); lead_rc=$?
lead_line=$(printf '%s\n' "$lead_out" | grep 'RESULTS:' || true)
colon_out=$(cd "$T/repo" && QSTATS_LIB=":colon/sp ace/qstats.q" q tests/run_all.q -q </dev/null 2>&1); colon_rc=$?
colon_line=$(printf '%s\n' "$colon_out" | grep 'RESULTS:' || true)
mkdir -p "$T/repo/empty space"
miss_lib_out=$(cd "$T/repo" && env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" QSTATS_LIB="$T/repo/empty space/qstats.q" q tests/run_all.q -q </dev/null 2>&1); miss_lib_rc=$?
miss_lib_ok=FAIL
[ "$miss_lib_rc" -ne 0 ] && printf '%s\n' "$miss_lib_out" | grep -q 'No such file or directory' && ! printf '%s\n' "$miss_lib_out" | grep -q 'RESULTS:' && miss_lib_ok=OK
ghost_lib_out=$(cd "$T/repo" && env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" QSTATS_LIB="ghost dir/qstats.q" q tests/run_all.q -q </dev/null 2>&1); ghost_lib_rc=$?
ghost_lib_ok=FAIL
[ "$ghost_lib_rc" -ne 0 ] && printf '%s\n' "$ghost_lib_out" | grep -q 'No such file or directory' && [ ! -e "$T/repo/ghost dir" ] && ghost_lib_ok=OK
cp "$T/b/qstats.q" "$T/trail /qstats.q"
trail_lib_out=$(cd "$T/repo" && QSTATS_LIB="$T/trail /qstats.q" q tests/run_all.q -q </dev/null 2>&1); trail_lib_rc=$?
trail_lib_line=$(printf '%s\n' "$trail_lib_out" | grep 'RESULTS:' || true)
tab_lib_dir=$(printf '%s/repo/tab\tdir' "$T")
mkdir -p "$tab_lib_dir"
cp "$T/b/qstats.q" "$tab_lib_dir/qstats.q"
tab_lib_out=$(cd "$T/repo" && QSTATS_LIB="$tab_lib_dir/qstats.q" q tests/run_all.q -q </dev/null 2>&1); tab_lib_rc=$?
tab_lib_ok=FAIL
[ "$tab_lib_rc" -ne 0 ] && printf '%s\n' "$tab_lib_out" | grep -q 'control whitespace in path' && tab_lib_ok=OK
check "suite passes from src/:$src_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$src_rc $src_line"
check "suite passes against the bundle with src/ hidden:$bun_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$bun_rc $bun_line"
check "suite passes when QSTATS_LIB path contains a space:$sp_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$sp_rc $sp_line"
check "suite passes when QSTATS_LIB has a leading space:$lead_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$lead_rc $lead_line"
check "suite passes when QSTATS_LIB starts with a colon:$colon_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$colon_rc $colon_line"
check "suite fails when QSTATS_LIB in space dir is missing (does not fall back to QHOME)" / "^OK$" echo "$miss_lib_ok"
check "suite fails when QSTATS_LIB is in missing space dir and does not create it" / "^OK$" echo "$ghost_lib_ok"
check "suite rejects QSTATS_LIB containing control whitespace" / "^OK$" echo "$tab_lib_ok"
check "suite passes when QSTATS_LIB is in trailing-space dir:$trail_lib_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$trail_lib_rc $trail_lib_line"
same=DIFFERENT; [ -n "$src_line" ] && [ "$src_line" = "$bun_line" ] && [ "$src_line" = "$sp_line" ] && [ "$src_line" = "$lead_line" ] && [ "$src_line" = "$colon_line" ] && [ "$src_line" = "$trail_lib_line" ] && same=SAME
check "bundle and src/ run the same tests" / "^SAME$" echo "$same"

echo "PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
