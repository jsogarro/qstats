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
list_dir(){
  for _e in "$1"/* "$1"/.[!.]* "$1"/..?*; do [ -e "$_e" ] && printf '%s ' "${_e##*/}"; done
}
mkrepo(){ mkdir -p "$1" && cp -R "$W/src" "$W/scripts" "$W/CHANGELOG.md" "$W/LICENSE" "$1/"; }
q_qhome(){ env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" "$@"; }
run_with_stdin(){ inp=$1; shift; "$@" < "$inp"; }
# main <file> <path>: a consumer script that loads <path>, then the smoke check
main(){ printf '.t.cwd:system "cd";\n\\l %s\n\\l %s\n' "$2" "$T/smoke.q" > "$1"; }

mkrepo "$T/repo"
cp -R "$W/tests" "$T/repo/"
mkdir -p "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/sp ace/broken" "$T/trail " "$T/nosrc" "$T/qh/qstats" "$T/qh sp/qstats" "$T/other" "$T/broken" "$T/b"
cp "$W/tests/packaging/smoke.q" "$T/smoke.q"
for d in "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/trail " "$T/qh/qstats" "$T/qh sp/qstats" "$T/broken"; do cp -R "$W/src" "$d/"; done
cp "$QHOME/q.k" "$T/qh/"
cp "$QHOME/q.k" "$T/qh sp/"
echo "'boom" >> "$T/broken/src/special.q"
cp -R "$T/broken/src" "$T/sp ace/broken/"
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
check "QHOME: load qstats/src/load.q from an unrelated directory" "$T/other" "SMOKE OK" q_qhome q "$T/qh.q" -q
check "QHOME with space: load qstats/src/load.q from / preserves cwd" / "SMOKE OK" env QHOME="$T/qh sp" QLIC="${QLIC:-$QHOME}" q "$T/qh.q" -q
printf '.t.cwd:system "cd";\n{system "l lib/qstats/src/load.q"}[];\n\\l %s\n' "$T/smoke.q" > "$T/proj/fn.q"
check "vendored: loaded from inside a function" "$T/proj" "SMOKE OK" q fn.q -q
check "space in path: in-repo load" "$T/sp ace/lib/qstats" "SMOKE OK" q "$T/in.q" -q
cp "$T/proj/main.q" "$T/sp ace/main.q"
check "space in path: vendored, relative path" "$T/sp ace" "SMOKE OK" q main.q -q
printf '.t.cwd:system "cd";\nr:@[system;"l %s/broken/src/load.q";{x}];\n-1 $[(r~"boom") and .t.cwd~system "cd";"RESTORED OK";"RESTORED FAIL ",-3!r];\nexit 0;\n' "$T" > "$T/broken.q"
check "failing module: error surfaces and the working directory is restored" "$T/other" "RESTORED OK" q "$T/broken.q" -q
cat <<'EOF' > "$T/broken_sp.q"
.t.cwd:system "cd";
r:@[system;"l broken/src/load.q";{x}];
-1 $[(r~"boom") and .t.cwd~system "cd";"RESTORED OK";"RESTORED FAIL ",-3!(r;system "cd")];
exit 0;
EOF
check "failing module under space path: error surfaces and cwd is restored" "$T/sp ace" "RESTORED OK" q "$T/broken_sp.q" -q

printf '.t.cwd:system "cd";\nvalue "\\n" sv read0 `:src/load.q;\n\\l %s\n' "$T/smoke.q" > "$T/text.q"
check "no file path recorded (loader evaluated from text): loads from src/ under the working directory" "$T/repo" "SMOKE OK" q "$T/text.q" -q
cat <<'EOF' > "$T/nosrc.q"
.t.cwd:system "cd";
r:@[value;"\n" sv read0 hsym `$getenv `QSTATS_LOADER;{x}];
-1 $[(r like "src*") and (.t.cwd~system "cd") and ()~key `:src;"NOSRC OK";"NOSRC FAIL ",-3!r];
exit 0;
EOF
check "no file path recorded in empty dir: fails with src error, does not create src/, preserves cwd" "$T/nosrc" "NOSRC OK" q_qhome QSTATS_LOADER="$T/repo/src/load.q" q "$T/nosrc.q" -q
check "trailing space in path: in-repo load" "$T/trail " "SMOKE OK" q "$T/in.q" -q
ghost=OK; [ -e "$T/trail" ] && ghost="FAIL ghost=$T/trail exists"
check "trailing space in path: no ghost directory created" / "^OK$" echo "$ghost"

mkdir -p "$T/missing_mod/src"
cp "$W/src/"*.q "$T/missing_mod/src/"
rm "$T/missing_mod/src/tests.q"
main "$T/miss_mod.q" "$T/missing_mod/src/load.q"
miss_mod_out=$(cd "$T/other" && q_qhome q "$T/miss_mod.q" -q </dev/null 2>&1); miss_mod_rc=$?
miss_mod_ok="FAIL rc=$miss_mod_rc $(printf '%s\n' "$miss_mod_out" | head -1)"
[ "$miss_mod_rc" -ne 0 ] && printf '%s\n' "$miss_mod_out" | grep -q 'No such file or directory' && ! printf '%s\n' "$miss_mod_out" | grep -q 'decoy' && miss_mod_ok=OK
check "missing module in src/ fails without loading QHOME decoy" / "^OK$" echo "$miss_mod_ok"

tab_dir=$(printf '%s/caller\ttab' "$T")
mkdir -p "$tab_dir" "$T/caller tab"
cp -R "$W/src" "$tab_dir/src"
main "$T/tab_cwd.q" "$T/repo/src/load.q"
check "caller cwd with tab: loads src/load.q and preserves cwd" "$tab_dir" "SMOKE OK" q "$T/tab_cwd.q" -q
cat <<'EOF' > "$T/tab_src.q"
.t.cwd:system "cd";
r:@[system;"l src/load.q";{x}];
-1 $[(r like "*control whitespace in path)") and .t.cwd~system "cd";"TAB OK";"TAB FAIL ",-3!(r;system "cd")];
exit 0;
EOF
check "src/ path with tab: rejects control whitespace and preserves cwd" "$tab_dir" "TAB OK" q "$T/tab_src.q" -q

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
  D711=""
  check "traverse-only 0711 src/: loads as non-owner" / "^rc=0 .*SMOKE OK$" echo "rc=$rc711 $(printf '%s\n' "$out711" | tail -1)"
else
  echo "  SKIP: traverse-only 0711 src/ (requires root and su)"
fi

printf '.t.cwd:system "cd";\n\\l src/load.q\n.dist.pnorm:{[x;m;s] 0n};\n\\l %s\n' "$T/smoke.q" > "$T/nan.q"
nan_out=$(cd "$T/repo" && q "$T/nan.q" -q </dev/null 2>&1); nan_rc=$?
nan_last=$(printf '%s\n' "$nan_out" | tail -1)
check "smoke.q rejects NaN with exit 1 and SMOKE FAIL" / "^rc=1 SMOKE FAIL$" echo "rc=$nan_rc $nan_last"

echo "== bundle"
v=$(sed -n 's/^## \[\([0-9][^]]*\)\].*/\1/p' "$T/repo/CHANGELOG.md" | head -1)
check "build_bundle.sh $v builds dist/qstats.q" "$T/repo" "^built dist/qstats.q" sh scripts/build_bundle.sh "$v"
first_line=$(head -1 "$T/repo/dist/qstats.q" 2>/dev/null)
ver_ok="FAIL line=$first_line"
case $first_line in "/ qstats $v "*) ver_ok=OK ;; esac
check "first line names the version" / "^OK$" echo "$ver_ok"
check "checksum file verifies" "$T/repo/dist" "qstats.q: OK" verify_sha256 qstats.q.sha256
notes="FAIL $(head -1 "$T/repo/dist/release-notes.md" 2>/dev/null)"
if [ -s "$T/repo/dist/release-notes.md" ] &&
   grep -Fq 'qstats.q' "$T/repo/dist/release-notes.md" &&
   grep -Fq 'src/load.q' "$T/repo/dist/release-notes.md" &&
   ! grep -q '^## ' "$T/repo/dist/release-notes.md" &&
   ! grep -q '^\[1\.' "$T/repo/dist/release-notes.md"; then
  notes=NOTES-OK
fi
check "release notes contain [$v] highlights without headings or link footers" / "^NOTES-OK$" echo "$notes"
(cd "$T/repo" && sh scripts/build_bundle.sh >"$T/noarg.out" 2>&1); rc=$?
noarg_ok="FAIL rc=$rc $(head -1 "$T/noarg.out")"
[ "$rc" -ne 0 ] && grep -q 'usage:' "$T/noarg.out" && noarg_ok=OK
check "build_bundle.sh fails with usage on missing version argument" / "^OK$" echo "$noarg_ok"
(cd "$T/repo" && sh scripts/build_bundle.sh 9.9.9 >"$T/rej.out" 2>&1); rc=$?
check "build_bundle.sh exits 1 for a version missing from CHANGELOG.md" / "^rc=1 CHANGELOG.md has no \[9.9.9\] section" echo "rc=$rc $(cat "$T/rej.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh v1.1.0 >"$T/badver.out" 2>&1); rc=$?
check "build_bundle.sh rejects invalid version v1.1.0" / "^rc=1 invalid version: v1\.1\.0$" echo "rc=$rc $(cat "$T/badver.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh '1.1.0/bad' >"$T/badslash.out" 2>&1); rc=$?
check "build_bundle.sh rejects version with invalid trailing char" / "^rc=1 invalid version: 1\.1\.0/bad$" echo "rc=$rc $(cat "$T/badslash.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh '1.1..' >"$T/wild.out" 2>&1); rc=$?
check "build_bundle.sh rejects regex wildcard version 1.1.." / "^rc=1 CHANGELOG\.md has no \[1\.1\.\.\] section$" echo "rc=$rc $(cat "$T/wild.out")"

mkrepo "$T/repo_nomod"
: > "$T/repo_nomod/src/load.q"
(cd "$T/repo_nomod" && sh scripts/build_bundle.sh "$v" >"$T/nomod.out" 2>&1); rc=$?
check "build_bundle.sh rejects empty src/load.q" / "^rc=1 no module names found in src/load\.q$" echo "rc=$rc $(cat "$T/nomod.out")"

mkrepo "$T/repo_missmod"
rm "$T/repo_missmod/src/tests.q"
(cd "$T/repo_missmod" && sh scripts/build_bundle.sh "$v" >"$T/missmod.out" 2>&1); rc=$?
check "build_bundle.sh rejects missing module src/tests.q" / "^rc=1 missing module: src/tests\.q$" echo "rc=$rc $(cat "$T/missmod.out")"

mkdir -p "$T/nosleep"
printf '#!/bin/sh\nexit 0\n' > "$T/nosleep/sleep"
chmod +x "$T/nosleep/sleep"
mkrepo "$T/repo_lock"
mkdir -p "$T/repo_lock/dist/.lock"
lock_out=$(cd "$T/repo_lock" && PATH="$T/nosleep:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rclock=$?
lock_ok="FAIL rc=$rclock lock=$([ -d "$T/repo_lock/dist/.lock" ] && echo held || echo gone) out=$lock_out"
[ "$rclock" -eq 1 ] && printf '%s\n' "$lock_out" | grep -Fq 'dist/.lock is held by another build' && [ -d "$T/repo_lock/dist/.lock" ] && lock_ok=OK
check "build_bundle.sh aborts when dist/.lock is held and preserves foreign lock" / "^OK$" echo "$lock_ok"

mkrepo "$T/repo_empty"
awk '!done && /^## \[/ { print "## [1.2.0]"; print ""; done = 1 } { print }' "$T/repo_empty/CHANGELOG.md" > "$T/repo_empty/CHANGELOG.md.tmp" && mv "$T/repo_empty/CHANGELOG.md.tmp" "$T/repo_empty/CHANGELOG.md"
(cd "$T/repo_empty" && sh scripts/build_bundle.sh 1.2.0 >"$T/empty.out" 2>&1); rc=$?
check "build_bundle.sh rejects empty CHANGELOG.md section" / "^rc=1 CHANGELOG\.md \[1\.2\.0\] section is empty$" echo "rc=$rc $(cat "$T/empty.out")"

mkrepo "$T/repo_100"
out100=$(cd "$T/repo_100" && sh scripts/build_bundle.sh 1.0.0 2>&1); rc100=$?
leak=OK
if [ "$rc100" -ne 0 ] || grep -q '^\[[^]]*\]:[[:space:]]' "$T/repo_100/dist/release-notes.md" 2>/dev/null; then
  leak="FAIL rc=$rc100 $(printf '%s\n' "$out100" | head -1)"
fi
check "build_bundle.sh 1.0.0 omits footer link references from release-notes.md" / "^OK$" echo "$leak"

mkrepo "$T/repo_atom"
mkdir -p "$T/repo_atom/dist"
printf '/ sentinel bundle\n' > "$T/repo_atom/dist/qstats.q"
rm "$T/repo_atom/LICENSE"
outatom=$(cd "$T/repo_atom" && sh scripts/build_bundle.sh "$v" 2>&1); rcatom=$?
atom="FAIL rc=$rcatom dist=$(list_dir "$T/repo_atom/dist") $(printf '%s\n' "$outatom" | head -1)"
[ "$rcatom" -ne 0 ] && [ "$(cat "$T/repo_atom/dist/qstats.q")" = "/ sentinel bundle" ] && [ "$(ls -A "$T/repo_atom/dist")" = "qstats.q" ] && atom=PRESERVED
check "build_bundle.sh fails atomically mid-stage without corrupting dist/qstats.q or leaving stage dir" / "^PRESERVED$" echo "$atom"

mkrepo "$T/repo_sig"
mkdir -p "$T/repo_sig/.git" "$T/repo_sig/dist"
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
sig_ok="FAIL rc=$sig_rc dist=$(list_dir "$T/repo_sig/dist") out=$sig_out"
[ "$sig_rc" -eq 143 ] && [ -z "$sig_out" ] && [ "$(cat "$T/repo_sig/dist/qstats.q")" = "/ sentinel bundle" ] && [ "$(ls -A "$T/repo_sig/dist")" = "qstats.q" ] && sig_ok=OK
check "build_bundle.sh exits 143 and cleans stage dir on SIGTERM" / "^OK$" echo "$sig_ok"

mkrepo "$T/repo_nonl"
tr -d '\n' < "$T/repo_nonl/LICENSE" > "$T/repo_nonl/LICENSE.tmp" && mv "$T/repo_nonl/LICENSE.tmp" "$T/repo_nonl/LICENSE"
(cd "$T/repo_nonl" && sh scripts/build_bundle.sh "$v" >/dev/null 2>&1)
main "$T/nonl.q" "$T/repo_nonl/dist/qstats.q"
check_exact "bundle built with LICENSE lacking trailing newline prints SMOKE OK" "$T/other" "SMOKE OK" q "$T/nonl.q" -q

mkrepo "$T/repo_cmt"
{
  printf '/ system each "l " ("load.q";"example.q")\n'
  awk 'index($0, "system each \"l \"") { print $0 " / see \"inline.q\""; next } { print }' "$T/repo_cmt/src/load.q"
} > "$T/repo_cmt/src/load.q.tmp" && mv "$T/repo_cmt/src/load.q.tmp" "$T/repo_cmt/src/load.q"
cmt_out=$(cd "$T/repo_cmt" && sh scripts/build_bundle.sh "$v" 2>&1); rccmt=$?
inlined="FAIL rc=$rccmt $(printf '%s\n' "$cmt_out" | head -1)"
[ "$rccmt" -eq 0 ] && [ -s "$T/repo_cmt/dist/qstats.q" ] && ! grep -Eq '^/ ---- src/(load|example|inline)\.q$' "$T/repo_cmt/dist/qstats.q" && inlined=OK
check "build_bundle.sh ignores quoted .q names in src/load.q comments" / "^OK$" echo "$inlined"

mkrepo "$T/repo_cl"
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
cat <<'EOF' > "$T/want_cl.md"

### Added
- See [hl] for details.

[hl]: https://example.com/hl

EOF
cl_out=$(cd "$T/repo_cl" && sh scripts/build_bundle.sh 1.1.0 2>&1); rccl=$?
cl_ok="FAIL rc=$rccl $(printf '%s\n' "$cl_out" | head -1)"
if [ "$rccl" -eq 0 ] && cmp -s "$T/want_cl.md" "$T/repo_cl/dist/release-notes.md"; then
  cl_ok=OK
fi
check "build_bundle.sh extracts exact section preserving in-section links and stopping at unbracketed ## headings" / "^OK$" echo "$cl_ok"

mkdir -p "$T/fakegit" "$T/failgit"
printf '#!/bin/sh\necho deadbeef\n' > "$T/fakegit/git"
printf '#!/bin/sh\nexit 128\n' > "$T/failgit/git"
chmod +x "$T/fakegit/git" "$T/failgit/git"

mkrepo "$T/repo_nogit"
nogit_out=$(cd "$T/repo_nogit" && PATH="$T/fakegit:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rcnogit=$?
nogit_hdr=$(head -1 "$T/repo_nogit/dist/qstats.q" 2>/dev/null)
nogit_ok="FAIL rc=$rcnogit hdr=$nogit_hdr out=$(printf '%s\n' "$nogit_out" | head -1)"
case "$nogit_hdr" in
  *"(commit unknown)"*) [ "$rcnogit" -eq 0 ] && nogit_ok=OK ;;
esac
check "build_bundle.sh stamps commit unknown when repo root has no .git" / "^OK$" echo "$nogit_ok"

mkrepo "$T/repo_git"
touch "$T/repo_git/.git"
git_out=$(cd "$T/repo_git" && PATH="$T/fakegit:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rcgit=$?
git_hdr=$(head -1 "$T/repo_git/dist/qstats.q" 2>/dev/null)
git_ok="FAIL rc=$rcgit hdr=$git_hdr out=$(printf '%s\n' "$git_out" | head -1)"
case "$git_hdr" in
  *"(commit deadbeef)"*) [ "$rcgit" -eq 0 ] && git_ok=OK ;;
esac
check "build_bundle.sh stamps git SHA when .git is present" / "^OK$" echo "$git_ok"

rm -rf "$T/repo_git/dist"
fgit_out=$(cd "$T/repo_git" && PATH="$T/failgit:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rcfgit=$?
fgit_hdr=$(head -1 "$T/repo_git/dist/qstats.q" 2>/dev/null)
fgit_ok="FAIL rc=$rcfgit hdr=$fgit_hdr out=$(printf '%s\n' "$fgit_out" | head -1)"
case "$fgit_hdr" in
  *"(commit unknown)"*) [ "$rcfgit" -eq 0 ] && fgit_ok=OK ;;
esac
check "build_bundle.sh falls back to commit unknown when git fails" / "^OK$" echo "$fgit_ok"

mkrepo "$T/repo_dir"
mkdir -p "$T/repo_dir/dist/release-notes.md"
printf '/ sentinel bundle\n' > "$T/repo_dir/dist/qstats.q"
dir_out=$(cd "$T/repo_dir" && sh scripts/build_bundle.sh "$v" 2>&1); rcdir=$?
dir_ok="FAIL rc=$rcdir dist=$(list_dir "$T/repo_dir/dist") out=$(printf '%s\n' "$dir_out" | head -1)"
if [ "$rcdir" -ne 0 ] && [ ! -e "$T/repo_dir/dist/release-notes.md/release-notes.md" ] && [ "$(cat "$T/repo_dir/dist/qstats.q")" = "/ sentinel bundle" ] && no_tmp_dirs "$T/repo_dir/dist"; then
  dir_ok=OK
fi
check "build_bundle.sh fails cleanly if a dist target is a directory" / "^OK$" echo "$dir_ok"

mkrepo "$T/repo_conc"
conc_ok=OK
for _i in 1 2 3 4 5; do
  (cd "$T/repo_conc" && sh scripts/build_bundle.sh 1.1.0 >/dev/null 2>&1) &
  p1=$!
  (cd "$T/repo_conc" && sh scripts/build_bundle.sh 1.0.0 >/dev/null 2>&1) &
  p2=$!
  wait "$p1"; r1=$?
  wait "$p2"; r2=$?
  win=$(head -1 "$T/repo_conc/dist/qstats.q" 2>/dev/null)
  notes_match=0
  case "$win" in
    "/ qstats 1.1.0 "*) grep -Fq 'qstats.q' "$T/repo_conc/dist/release-notes.md" 2>/dev/null && notes_match=1 ;;
    "/ qstats 1.0.0 "*) grep -Fq 'First stable release' "$T/repo_conc/dist/release-notes.md" 2>/dev/null && notes_match=1 ;;
  esac
  if [ "$r1" -ne 0 ] || [ "$r2" -ne 0 ] || [ "$notes_match" -ne 1 ] || ! (cd "$T/repo_conc/dist" && verify_sha256 qstats.q.sha256 >/dev/null 2>&1) || ! no_tmp_dirs "$T/repo_conc/dist"; then
    conc_ok="FAIL iter=$_i r1=$r1 r2=$r2 notes_match=$notes_match win=$win"
    break
  fi
done
check "build_bundle.sh serializes concurrent builds without corrupting bundle, notes, checksums, or locks" / "^OK$" echo "$conc_ok"

mkrepo "$T/repo_pipe"
(cd "$T/repo_pipe" && sh scripts/build_bundle.sh 9.9.9 2>&1) | head -c 0 || true
pipe_err_ok="FAIL dist=$(list_dir "$T/repo_pipe/dist")"
[ -d "$T/repo_pipe/dist" ] && no_tmp_dirs "$T/repo_pipe/dist" && pipe_err_ok=OK
check "build_bundle.sh cleans up staging and lock dirs on error-path SIGPIPE" / "^OK$" echo "$pipe_err_ok"

(cd "$T/repo_pipe" && sh scripts/build_bundle.sh "$v" 2>/dev/null) | head -c 0 || true
pipe_ok="FAIL dist=$(list_dir "$T/repo_pipe/dist")"
[ -s "$T/repo_pipe/dist/qstats.q" ] && no_tmp_dirs "$T/repo_pipe/dist" && pipe_ok=OK
check "build_bundle.sh cleans up lock dir and keeps bundle on stdout SIGPIPE" / "^OK$" echo "$pipe_ok"

cp "$T/repo/dist/qstats.q" "$T/b/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/qh/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/sp ace/lib/" 2>/dev/null
main "$T/b_abs.q" "$T/b/qstats.q"
check_exact "bundle: absolute path from /" / "SMOKE OK" q "$T/b_abs.q" -q
main "$T/b_qh.q" qstats.q
check_exact "bundle: QHOME, load qstats.q from an unrelated directory" "$T/other" "SMOKE OK" q_qhome q "$T/b_qh.q" -q
main "$T/sp ace/b.q" lib/qstats.q
check_exact "bundle: relative path, space in the working directory" "$T/sp ace" "SMOKE OK" q b.q -q

echo "== full suite"
src_out=$(cd "$T/repo" && q tests/run_all.q -q </dev/null 2>&1); src_rc=$?
src_line=$(printf '%s\n' "$src_out" | grep 'RESULTS:' || true)
mv "$T/repo/src" "$T/repo/src.hidden"
bun_out=$(cd "$T/repo" && QSTATS_LIB="$T/b/qstats.q" q tests/run_all.q -q </dev/null 2>&1); bun_rc=$?
bun_line=$(printf '%s\n' "$bun_out" | grep 'RESULTS:' || true)

mkdir -p "$T/lite_repo/tests/tieout" "$T/lite_repo/tests/unit"
cp "$W/tests/run_all.q" "$T/lite_repo/tests/run_all.q"
awk '/^\\l / { print $2 }' "$W/tests/run_all.q" | while IFS= read -r f; do
  : > "$T/lite_repo/$f"
done
printf '.tst.assert["lite";1e-6>abs 0.5-.dist.pnorm[0f;0f;1f]];\n' > "$T/lite_repo/tests/unit/test_linalg.q"

mkdir -p "$T/lite_repo/ lead" "$T/lite_repo/lead" "$T/lite_repo/:colon/sp ace" "$T/lite_repo/empty space"
cp "$T/b/qstats.q" "$T/lite_repo/ lead/qstats.q"
echo "'decoy" > "$T/lite_repo/lead/qstats.q"
cp "$T/b/qstats.q" "$T/lite_repo/:colon/sp ace/qstats.q"
lead_out=$(cd "$T/lite_repo" && QSTATS_LIB=" lead/qstats.q" q tests/run_all.q -q </dev/null 2>&1); lead_rc=$?
lead_line=$(printf '%s\n' "$lead_out" | grep 'RESULTS:' || true)
colon_out=$(cd "$T/lite_repo" && QSTATS_LIB=":colon/sp ace/qstats.q" q tests/run_all.q -q </dev/null 2>&1); colon_rc=$?
colon_line=$(printf '%s\n' "$colon_out" | grep 'RESULTS:' || true)
miss_lib_out=$(cd "$T/lite_repo" && q_qhome QSTATS_LIB="$T/lite_repo/empty space/qstats.q" q tests/run_all.q -q </dev/null 2>&1); miss_lib_rc=$?
miss_lib_ok="FAIL rc=$miss_lib_rc $(printf '%s\n' "$miss_lib_out" | head -1)"
[ "$miss_lib_rc" -ne 0 ] && printf '%s\n' "$miss_lib_out" | grep -q 'No such file or directory' && ! printf '%s\n' "$miss_lib_out" | grep -q 'RESULTS:' && miss_lib_ok=OK
ghost_lib_out=$(cd "$T/lite_repo" && q_qhome QSTATS_LIB="ghost dir/qstats.q" q tests/run_all.q -q </dev/null 2>&1); ghost_lib_rc=$?
ghost_lib_ok="FAIL rc=$ghost_lib_rc $(printf '%s\n' "$ghost_lib_out" | head -1)"
[ "$ghost_lib_rc" -ne 0 ] && printf '%s\n' "$ghost_lib_out" | grep -q 'No such file or directory' && [ ! -e "$T/lite_repo/ghost dir" ] && ghost_lib_ok=OK
cp "$T/b/qstats.q" "$T/trail /qstats.q"
trail_lib_out=$(cd "$T/lite_repo" && QSTATS_LIB="$T/trail /qstats.q" q tests/run_all.q -q </dev/null 2>&1); trail_lib_rc=$?
trail_lib_line=$(printf '%s\n' "$trail_lib_out" | grep 'RESULTS:' || true)
trail_lib_ghost=OK; [ -e "$T/trail" ] && trail_lib_ghost="FAIL ghost=$T/trail exists"
tab_lib_dir=$(printf '%s/lite_repo/tab\tdir' "$T")
mkdir -p "$tab_lib_dir"
cp "$T/b/qstats.q" "$tab_lib_dir/qstats.q"
tab_lib_out=$(cd "$T/lite_repo" && QSTATS_LIB="$tab_lib_dir/qstats.q" q tests/run_all.q -q </dev/null 2>&1); tab_lib_rc=$?
tab_lib_ok="FAIL rc=$tab_lib_rc $(printf '%s\n' "$tab_lib_out" | head -1)"
[ "$tab_lib_rc" -ne 0 ] && printf '%s\n' "$tab_lib_out" | grep -q 'control whitespace in path' && tab_lib_ok=OK
echo "'boom" > "$T/sp ace/broken_bundle.q"
boom_lib_out=$(cd "$T/lite_repo" && QSTATS_LIB="$T/sp ace/broken_bundle.q" q tests/run_all.q -q </dev/null 2>&1); boom_lib_rc=$?
boom_lib_ok="FAIL rc=$boom_lib_rc $(printf '%s\n' "$boom_lib_out" | head -1)"
[ "$boom_lib_rc" -ne 0 ] && printf '%s\n' "$boom_lib_out" | grep -q 'boom' && ! printf '%s\n' "$boom_lib_out" | grep -q 'RESULTS:' && boom_lib_ok=OK

check "suite passes from src/:$src_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$src_rc $src_line"
check "suite passes against the bundle with src/ hidden:$bun_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$bun_rc $bun_line"
check "suite passes when QSTATS_LIB has a leading space:$lead_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$lead_rc $lead_line"
check "suite passes when QSTATS_LIB starts with a colon:$colon_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$colon_rc $colon_line"
check "suite fails when QSTATS_LIB in space dir is missing (does not fall back to QHOME)" / "^OK$" echo "$miss_lib_ok"
check "suite fails when QSTATS_LIB is in missing space dir and does not create it" / "^OK$" echo "$ghost_lib_ok"
check "suite rejects QSTATS_LIB containing control whitespace" / "^OK$" echo "$tab_lib_ok"
check "suite fails when QSTATS_LIB in space dir errors during load" / "^OK$" echo "$boom_lib_ok"
check "suite passes when QSTATS_LIB is in trailing-space dir:$trail_lib_line" / "^rc=0 .*RESULTS: [1-9][0-9]* passed, 0 failed" echo "rc=$trail_lib_rc $trail_lib_line"
check "suite with trailing-space QSTATS_LIB creates no ghost directory" / "^OK$" echo "$trail_lib_ghost"
same="FAIL src='$src_line' bun='$bun_line'"
[ -n "$src_line" ] && [ "$src_line" = "$bun_line" ] && same=SAME
check "bundle and src/ run the same tests" / "^SAME$" echo "$same"

echo "PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
