#!/bin/sh
# Packaging tests: qstats loads from any working directory, from a vendored path,
# through QHOME, and as the single-file bundle. Needs kdb+ 4.1 (q on PATH, QHOME
# set, a licence) and sha256sum or shasum:
#   sh tests/packaging/run.sh
# A scenario passes only when its command exits 0 and prints its marker, so a q
# that fails to start or to load cannot pass. Everything is copied to a temp dir;
# the repo is not written.
set -u
unset CDPATH QSTATS_QUIET
: "${QHOME:?set QHOME to your q home directory}"
if [ -n "${PEACHQ_Q:-}" ]; then
  case $PEACHQ_Q in
    */*) ;;
    *) _pq=$(command -v -- "$PEACHQ_Q" 2>/dev/null) && case $_pq in */*) PEACHQ_Q=$_pq ;; esac ;;
  esac
  case $PEACHQ_Q in
    /*) ;;
    */*)
      _pq_dir=$(cd -P "$(dirname "./$PEACHQ_Q")" && pwd -P) || exit 1
      _pq_base=$(basename "./$PEACHQ_Q") || exit 1
      PEACHQ_Q="${_pq_dir%/}/$_pq_base"
      ;;
  esac
fi
W=$(cd "$(dirname "$0")/../.." && pwd -P) || exit 1
T=$(mktemp -d) && T=$(cd "$T" && pwd -P) || exit 1
case $T in
  *[[:space:]]*)
    rm -rf "$T"
    T=$(mktemp -d /tmp/qstats-pkg.XXXXXX) && T=$(cd "$T" && pwd -P) || exit 1
    ;;
esac
[ -n "$T" ] && [ -d "$T" ] || exit 1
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
# check_val <name> <regex> <value>
check_val(){
  nm=$1; want=$2; val=$3
  if printf '%s\n' "$val" | grep -q -- "$want"; then pass=$((pass+1)); echo "  PASS: $nm"
  else fail=$((fail+1)); echo "  FAIL: $nm"; printf '%s\n' "$val" | head -6 | sed 's/^/        /'; fi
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
mkrepo(){ mkdir -p "$1" && cp -R "$W/src" "$W/scripts" "$W/CHANGELOG.md" "$W/LICENSE" "$W/init.q" "$1/"; }
q_clean(){ env QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" "$@"; }
q_qhome(){ env QHOME="$T/qh" QLIC="${QLIC:-$QHOME}" "$@"; }
run_with_stdin(){ inp=$1; shift; "$@" < "$inp"; }
# main <file> <path>: a consumer script that loads <path>, then the smoke check
main(){ printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l %s\n\\l %s\n' "$2" "$T/smoke.q" > "$1"; }

mkrepo "$T/repo"
cp -R "$W/tests" "$T/repo/"
mkdir -p "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/sp ace/broken" "$T/trail " "$T/nosrc" "$T/qh_clean" "$T/qh/qstats" "$T/qh/src" "$T/qh sp/qstats" "$T/other" "$T/broken" "$T/b"
cp "$W/tests/packaging/smoke.q" "$T/smoke.q"
for d in "$T/proj/lib/qstats" "$T/sp ace/lib/qstats" "$T/trail " "$T/qh/qstats" "$T/qh sp/qstats" "$T/broken"; do cp -R "$W/src" "$d/"; done
cp "$W/init.q" "$T/qh sp/qstats/"
mkdir -p "$T/qh sp/qstats_broken"
cp "$W/init.q" "$T/qh sp/qstats_broken/"
cp "$QHOME/q.k" "$T/qh_clean/"
cp "$QHOME/q.k" "$T/qh/"
cp "$QHOME/q.k" "$T/qh sp/"
echo "'boom" >> "$T/broken/src/special.q"
cp -R "$T/broken/src" "$T/sp ace/broken/"
cp -R "$T/broken/src" "$T/qh sp/qstats_broken/"
# same-named files directly under QHOME must not shadow the modules or loader
echo "'decoy" > "$T/qh/linalg.q"; echo "'decoy" > "$T/qh/tests.q"; echo "'decoy" > "$T/qh/optimize.q"; echo "'decoy" > "$T/qh/src/load.q"

echo "== loader"
main "$T/in.q" src/load.q
in_out=$(cd "$T/repo" && q_clean q "$T/in.q" -q </dev/null 2>&1); in_rc=$?
check_val "in-repo: load src/load.q from the repo root" "^rc=0 .*SMOKE OK$" "rc=$in_rc $(printf '%s\n' "$in_out" | tail -1)"
in_banner="FAIL rc=$in_rc"
[ "$in_rc" -eq 0 ] && printf '%s\n' "$in_out" | grep -Fq "qstats loaded. Namespaces: .special .dist .la .desc .htest .lm .diag .opt .model" && in_banner=OK
check_val "in-repo: src/load.q prints namespace banner" "^OK$" "$in_banner"
check_exact "in-repo: QSTATS_QUIET=1 suppresses namespace banner" "$T/repo" "SMOKE OK" env QSTATS_QUIET=1 QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/in.q" -q
check_exact "in-repo: QSTATS_QUIET=yes suppresses namespace banner" "$T/repo" "SMOKE OK" env QSTATS_QUIET=yes QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/in.q" -q
check_exact "in-repo: QSTATS_QUIET=00 suppresses namespace banner" "$T/repo" "SMOKE OK" env QSTATS_QUIET=00 QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/in.q" -q
q0_out=$(cd "$T/repo" && env QSTATS_QUIET=0 QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/in.q" -q </dev/null 2>&1); q0_rc=$?
q0_ok="FAIL rc=$q0_rc"
[ "$q0_rc" -eq 0 ] && printf '%s\n' "$q0_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$q0_out" | tail -1 | grep -Eq '^SMOKE OK$' && q0_ok=OK
check_val "in-repo: QSTATS_QUIET=0 keeps namespace banner" "^OK$" "$q0_ok"
qe_out=$(cd "$T/repo" && env QSTATS_QUIET="" QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/in.q" -q </dev/null 2>&1); qe_rc=$?
qe_ok="FAIL rc=$qe_rc"
[ "$qe_rc" -eq 0 ] && printf '%s\n' "$qe_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$qe_out" | tail -1 | grep -Eq '^SMOKE OK$' && qe_ok=OK
check_val "in-repo: QSTATS_QUIET='' keeps namespace banner" "^OK$" "$qe_ok"
init_exists="FAIL missing init.q"
[ -f "$W/init.q" ] && init_exists=OK
check_val "repo root includes module entry init.q" "^OK$" "$init_exists"
cat <<EOF > "$T/init_direct.q"
.t.cwd:system "cd";
.t.ns0:key \`;
\\l $T/repo/init.q
if[(not (enlist "0")~getenv \`QSTATS_QUIET) or (\`\$"_qstats_quiet") in key \`.Q;-1 "QUIET FAIL";exit 1];
\\l $T/smoke.q
EOF
check_exact "init.q: direct \\l loads quietly, keeps root clean, restores cwd and QSTATS_QUIET=0" "$T/other" "SMOKE OK" \
  env QSTATS_QUIET=0 QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/init_direct.q" -q
cat <<EOF > "$T/init_rel.q"
.t.cwd:system "cd";
.t.ns0:key \`;
\\l init.q
if[(not ":UNSET"~first system "sh -c 'printf %s \${QSTATS_QUIET+SET}:\${QSTATS_QUIET-UNSET}'") or (\`\$"_qstats_quiet") in key \`.Q;-1 "QUIET FAIL";exit 1];
\\l $T/smoke.q
EOF
check_exact "init.q: in-repo relative \\l init.q leaves QSTATS_QUIET unset in OS environ and cleans .Q" "$T/repo" "SMOKE OK" \
  q_clean q "$T/init_rel.q" -q
cat <<EOF > "$T/init_yes.q"
.t.cwd:system "cd";
.t.ns0:key \`;
\\l $T/repo/init.q
if[(not "yes"~getenv \`QSTATS_QUIET) or (\`\$"_qstats_quiet") in key \`.Q;-1 "QUIET FAIL";exit 1];
\\l $T/smoke.q
EOF
check_exact "init.q: direct \\l preserves pre-existing QSTATS_QUIET=yes without banner" "$T/other" "SMOKE OK" \
  env QSTATS_QUIET=yes QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/init_yes.q" -q
cat <<EOF > "$T/init_text.q"
.t.cwd:system "cd";
.t.ns0:key \`;
value "\\n" sv read0 \`:init.q;
if[(not (enlist "0")~getenv \`QSTATS_QUIET) or (\`\$"_qstats_quiet") in key \`.Q;-1 "QUIET FAIL";exit 1];
\\l $T/smoke.q
EOF
check_exact "init.q: text evaluation in repo root loads quietly and preserves QSTATS_QUIET=0" "$T/repo" "SMOKE OK" \
  env QSTATS_QUIET=0 QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/init_text.q" -q
cat <<'EOF' > "$T/init_nosrc.q"
.t.cwd:system "cd";
r:@[value;"\n" sv read0 hsym `$getenv `QSTATS_INIT;{x}];
ok:(r like "./src/load.q. OS reports: No such file or directory*") and (not r like "*decoy*") and (.t.cwd~system "cd") and ()~key `:src;
-1 $[ok;"INIT NOSRC OK";"INIT NOSRC FAIL ",-3!r];
exit $[ok;0;1];
EOF
check_exact "init.q: text evaluation in empty dir fails without loading QHOME decoy" "$T/nosrc" "INIT NOSRC OK" \
  q_qhome QSTATS_INIT="$T/repo/init.q" q "$T/init_nosrc.q" -q
cat <<'EOF' > "$T/init_mod.q"
.t.cwd:system "cd";
.t.ns0:key `;
system "d .m";
system "l ",getenv `QSTATS_INIT;
system "d .";
{
  ns:`la`special`dist`desc`htest`lm`diag`opt`model`mle;
  ok:all (
    99h=type .m.export;
    (key .m.export)~ns;
    (asc key `.m)~asc ``export;
    all {[k] .m.export[k]~value ` sv `,k} each ns;
    (all .t.ns0 in key `) and (`m in key `) and (asc (key `) except .t.ns0,`m`t)~asc ns;
    0=count key `.;
    not (`$"_qstats_quiet") in key `.Q;
    (enlist "0")~getenv `QSTATS_QUIET;
    .t.cwd~system "cd"
  );
  -1 $[ok;"INIT MOD OK";"INIT MOD FAIL"];
  exit $[ok;0;1];
 }[];
EOF
check_exact "init.q: \\l inside .m exports all ten namespaces cleanly without banner" "$T/other" "INIT MOD OK" \
  env QSTATS_QUIET=0 QSTATS_INIT="$T/repo/init.q" QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/init_mod.q" -q
cat <<'EOF' > "$T/load_metrics.q"
system "d .metrics";
system "l ",getenv `QSTATS_LOAD;
system "d .";
-1 $[1e-6>abs 0.5-.dist.pnorm[0f;0f;1f];"METRICS OK";"METRICS FAIL"];
exit 0;
EOF
met_out=$(cd "$T/other" && env QSTATS_LOAD="$T/repo/src/load.q" QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/load_metrics.q" -q </dev/null 2>&1); met_rc=$?
met_ok="FAIL rc=$met_rc"
[ "$met_rc" -eq 0 ] && printf '%s\n' "$met_out" | grep -Fq "qstats loaded. Namespaces:" && printf '%s\n' "$met_out" | tail -n 1 | grep -Eq '^METRICS OK$' && met_ok=OK
check_val "src/load.q inside non-.m namespace (.metrics) still prints banner" "^OK$" "$met_ok"
cat <<EOF > "$T/init_qh.q"
.t.cwd:system "cd";
.t.ns0:key \`;
\\l qstats/init.q
if[(not (enlist "0")~getenv \`QSTATS_QUIET) or (\`\$"_qstats_quiet") in key \`.Q;-1 "QUIET FAIL";exit 1];
\\l $T/smoke.q
EOF
check_exact "init.q: QHOME with space from / loads quietly and restores / cwd" / "SMOKE OK" \
  env QSTATS_QUIET=0 QHOME="$T/qh sp" QLIC="${QLIC:-$QHOME}" q "$T/init_qh.q" -q
check_exact "init.q: QHOME with space from trailing-space cwd loads quietly and restores cwd and QSTATS_QUIET=0" "$T/trail " "SMOKE OK" \
  env QSTATS_QUIET=0 QHOME="$T/qh sp" QLIC="${QLIC:-$QHOME}" q "$T/init_qh.q" -q
init_ghost=OK; if [ -e "$T/trail" ]; then init_ghost="FAIL ghost=$T/trail exists"; rm -rf "$T/trail"; fi
check_val "init.q: trailing-space cwd creates no ghost directory" "^OK$" "$init_ghost"
cat <<'EOF' > "$T/init_qh_broken.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[system;"l qstats_broken/init.q";{x}];
ok:(r~"boom") and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET) and not (`$"_qstats_quiet") in key `.Q;
-1 $[ok;"RESTORED OK";"RESTORED FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "init.q: failing module under space QHOME restores cwd and QSTATS_QUIET=0" "$T/other" "RESTORED OK" \
  env QSTATS_QUIET=0 QHOME="$T/qh sp" QLIC="${QLIC:-$QHOME}" q "$T/init_qh_broken.q" -q
printf '%s\n' '-1@-3!key `;' 'exit 0;' > "$T/ns0.q"
q_ns0=$(cd "$T/other" && q_clean q "$T/ns0.q" -q </dev/null 2>/dev/null) || exit 1
bt='`'
printf '%s\n' "$q_ns0" | grep -Eq "^${bt}[A-Za-z0-9_${bt}]*$" || exit 1
printf '.t.cwd:getenv `T_CWD;\n.t.ns0:%s;\n\\l %s\n' "$q_ns0" "$T/smoke.q" > "$T/stdin.q"
check "in-repo: q src/load.q on the command line" "$T/repo" "SMOKE OK" run_with_stdin "$T/stdin.q" q_clean env T_CWD="$T/repo" q src/load.q -q
main "$T/proj/main.q" lib/qstats/src/load.q
check "vendored: relative path from the consumer root" "$T/proj" "SMOKE OK" q_clean q main.q -q
check_exact "vendored: QSTATS_QUIET=1 suppresses namespace banner" "$T/proj" "SMOKE OK" env QSTATS_QUIET=1 QHOME="$T/qh_clean" QLIC="${QLIC:-$QHOME}" q "$T/proj/main.q" -q
main "$T/abs.q" "$T/proj/lib/qstats/src/load.q"
check "vendored: absolute path from /" / "SMOKE OK" q_clean q "$T/abs.q" -q
main "$T/qh.q" qstats/src/load.q
check "QHOME: load qstats/src/load.q from an unrelated directory" "$T/other" "SMOKE OK" q_qhome q "$T/qh.q" -q
check "QHOME with space: load qstats/src/load.q from / preserves cwd" / "SMOKE OK" env QHOME="$T/qh sp" QLIC="${QLIC:-$QHOME}" q "$T/qh.q" -q
printf '.t.cwd:system "cd";\n.t.ns0:key `;\n{system "l lib/qstats/src/load.q"}[];\n\\l %s\n' "$T/smoke.q" > "$T/proj/fn.q"
check "vendored: loaded from inside a function" "$T/proj" "SMOKE OK" q_clean q fn.q -q
check "space in path: in-repo load" "$T/sp ace/lib/qstats" "SMOKE OK" q_clean q "$T/in.q" -q
cp "$T/proj/main.q" "$T/sp ace/main.q"
check "space in path: vendored, relative path" "$T/sp ace" "SMOKE OK" q_clean q main.q -q
printf '.t.cwd:system "cd";\nr:@[system;"l %s/broken/src/load.q";{x}];\n-1 $[(r~"boom") and .t.cwd~system "cd";"RESTORED OK";"RESTORED FAIL ",-3!r];\nexit 0;\n' "$T" > "$T/broken.q"
check "failing module: error surfaces and the working directory is restored" "$T/other" "RESTORED OK" q_clean q "$T/broken.q" -q
cat <<'EOF' > "$T/broken_sp.q"
.t.cwd:system "cd";
r:@[system;"l broken/src/load.q";{x}];
-1 $[(r~"boom") and .t.cwd~system "cd";"RESTORED OK";"RESTORED FAIL ",-3!(r;system "cd")];
exit 0;
EOF
check "failing module under space path: error surfaces and cwd is restored" "$T/sp ace" "RESTORED OK" q_clean q "$T/broken_sp.q" -q

printf '%s\n' '.t.cwd:system "cd";' '.t.ns0:key `;' 'value "\n" sv read0 `:src/load.q;' "\\l $T/smoke.q" > "$T/text.q"
check "no file path recorded (loader evaluated from text): loads from src/ under the working directory" "$T/repo" "SMOKE OK" q_clean q "$T/text.q" -q
cat <<'EOF' > "$T/nosrc.q"
.t.cwd:system "cd";
r:@[value;"\n" sv read0 hsym `$getenv `QSTATS_LOADER;{x}];
-1 $[(r like "src*") and (.t.cwd~system "cd") and ()~key `:src;"NOSRC OK";"NOSRC FAIL ",-3!r];
exit 0;
EOF
check "no file path recorded in empty dir: fails with src error, does not create src/, preserves cwd" "$T/nosrc" "NOSRC OK" q_qhome QSTATS_LOADER="$T/repo/src/load.q" q "$T/nosrc.q" -q
check "trailing space in path: in-repo load" "$T/trail " "SMOKE OK" q_clean q "$T/in.q" -q
ghost=OK; if [ -e "$T/trail" ]; then ghost="FAIL ghost=$T/trail exists"; rm -rf "$T/trail"; fi
check_val "trailing space in path: no ghost directory created" "^OK$" "$ghost"

mkdir -p "$T/missing_mod/src"
cp "$W/src/"*.q "$T/missing_mod/src/"
rm "$T/missing_mod/src/tests.q"
main "$T/miss_mod.q" "$T/missing_mod/src/load.q"
miss_mod_out=$(cd "$T/other" && q_qhome q "$T/miss_mod.q" -q </dev/null 2>&1); miss_mod_rc=$?
miss_mod_ok="FAIL rc=$miss_mod_rc $(printf '%s\n' "$miss_mod_out" | head -1)"
[ "$miss_mod_rc" -ne 0 ] && printf '%s\n' "$miss_mod_out" | grep -q 'No such file or directory' && ! printf '%s\n' "$miss_mod_out" | grep -q 'decoy' && miss_mod_ok=OK
check_val "missing module in src/ fails without loading QHOME decoy" "^OK$" "$miss_mod_ok"

tab_dir=$(printf '%s/caller\ttab' "$T")
mkdir -p "$tab_dir" "$T/caller tab"
cp -R "$W/src" "$tab_dir/src"
main "$T/tab_cwd.q" "$T/repo/src/load.q"
check "caller cwd with tab: loads src/load.q and preserves cwd" "$tab_dir" "SMOKE OK" q_clean q "$T/tab_cwd.q" -q
cat <<'EOF' > "$T/tab_src.q"
.t.cwd:system "cd";
r:@[system;"l src/load.q";{x}];
-1 $[(r like "*control whitespace in path)") and .t.cwd~system "cd";"TAB OK";"TAB FAIL ",-3!(r;system "cd")];
exit 0;
EOF
check "src/ path with tab: rejects control whitespace and preserves cwd" "$tab_dir" "TAB OK" q_clean q "$T/tab_src.q" -q
cat <<'EOF' > "$T/init_tab_cwd.q"
.t.cwd:system "cd";
.t.q:getenv `QSTATS_QUIET;
r:@[system;"l qstats/init.q";{x}];
ok:(r~(.t.cwd," (control whitespace in path)")) and (.t.cwd~system "cd") and (.t.q~getenv `QSTATS_QUIET);
-1 $[ok;"TAB OK";"TAB FAIL ",-3!(r;system "cd";getenv `QSTATS_QUIET)];
exit $[ok;0;1];
EOF
check_exact "init.q: caller cwd with tab under space QHOME rejects control whitespace and preserves cwd and QSTATS_QUIET=0" "$tab_dir" "TAB OK" \
  env QSTATS_QUIET=0 QHOME="$T/qh sp" QLIC="${QLIC:-$QHOME}" q "$T/init_tab_cwd.q" -q

if [ "$(id -u)" -eq 0 ] && command -v su >/dev/null 2>&1 && su -s /bin/sh nobody -c true >/dev/null 2>&1; then
  D711=$(mktemp -d /tmp/qstats-711.XXXXXX) && [ -n "$D711" ] && [ -d "$D711" ] || exit 1
  chmod 0755 "$D711"
  mkdir -p "$D711/src" "$D711/qh"
  cp "$QHOME/q.k" "$D711/qh/"
  chmod 0755 "$D711/qh"
  chmod 0644 "$D711/qh/q.k"
  cp "$W/src/"*.q "$D711/src/"
  cp "$W/tests/packaging/smoke.q" "$D711/smoke.q"
  chmod 0644 "$D711/src/"*.q "$D711/smoke.q"
  chmod 0711 "$D711/src"
  printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l %s/src/load.q\n\\l %s/smoke.q\n' "$D711" "$D711" > "$D711/t711.q"
  chmod 0644 "$D711/t711.q"
  # shellcheck disable=SC2016 # $TEST_Q is expanded by nobody's sh, not the parent shell
  out711=$(env QHOME="$D711/qh" QLIC="${QLIC:-$QHOME}" TEST_Q="$D711/t711.q" su -s /bin/sh nobody -c 'exec q "$TEST_Q" -q' </dev/null 2>&1); rc711=$?
  rm -rf "$D711"
  D711=""
  check_val "traverse-only 0711 src/: loads as non-owner" "^rc=0 .*SMOKE OK$" "rc=$rc711 $(printf '%s\n' "$out711" | tail -1)"
else
  echo "  SKIP: traverse-only 0711 src/ (requires root and Linux su)"
fi

printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l src/load.q\n.dist.pnorm:{[x;m;s] 0n};\n\\l %s\n' "$T/smoke.q" > "$T/nan.q"
nan_out=$(cd "$T/repo" && q_clean q "$T/nan.q" -q </dev/null 2>&1); nan_rc=$?
nan_last=$(printf '%s\n' "$nan_out" | tail -1)
check_val "smoke.q rejects NaN with exit 1 and SMOKE FAIL" "^rc=1 SMOKE FAIL$" "rc=$nan_rc $nan_last"

printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l src/load.q\n.dist.pnorm:{[x;m;s] 0.5 0.5};\n\\l %s\n' "$T/smoke.q" > "$T/nonscalar.q"
ns_out=$(cd "$T/repo" && q_clean q "$T/nonscalar.q" -q </dev/null 2>&1); ns_rc=$?
ns_last=$(printf '%s\n' "$ns_out" | tail -1)
check_val "smoke.q rejects non-scalar .dist.pnorm with exit 1 and SMOKE FAIL" "^rc=1 SMOKE FAIL$" "rc=$ns_rc $ns_last"

printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l src/load.q\n.t.extra:1;\n\\l %s\n' "$T/smoke.q" > "$T/tpoll.q"
tp_out=$(cd "$T/repo" && q_clean q "$T/tpoll.q" -q </dev/null 2>&1); tp_rc=$?
tp_last=$(printf '%s\n' "$tp_out" | tail -1)
check_val "smoke.q rejects .t namespace pollution with exit 1 and SMOKE FAIL" "^rc=1 SMOKE FAIL$" "rc=$tp_rc $tp_last"

printf '.t.cwd:system "cd";\n.t.ns0:key `;\n\\l src/load.q\n.pq.extra:1;\n\\l %s\n' "$T/smoke.q" > "$T/nspoll.q"
np_out=$(cd "$T/repo" && q_clean q "$T/nspoll.q" -q </dev/null 2>&1); np_rc=$?
np_last=$(printf '%s\n' "$np_out" | tail -1)
check_val "smoke.q rejects unexpected top-level namespace pollution with exit 1 and SMOKE FAIL" "^rc=1 SMOKE FAIL$" "rc=$np_rc $np_last"

echo "== bundle"
v=$(sed -n 's/^## \[\([0-9][^]]*\)\].*/\1/p' "$T/repo/CHANGELOG.md" | head -1)
check "build_bundle.sh $v builds dist/qstats.q" "$T/repo" "^built dist/qstats.q" sh scripts/build_bundle.sh "$v"
first_line=$(head -1 "$T/repo/dist/qstats.q" 2>/dev/null)
ver_ok="FAIL line=$first_line"
case $first_line in "/ qstats $v "*) ver_ok=OK ;; esac
check_val "first line names the version" "^OK$" "$ver_ok"
check "checksum file verifies" "$T/repo/dist" "qstats.q: OK" verify_sha256 qstats.q.sha256
notes="FAIL $(head -1 "$T/repo/dist/release-notes.md" 2>/dev/null)"
if [ -s "$T/repo/dist/release-notes.md" ] &&
   ! grep -q '^## ' "$T/repo/dist/release-notes.md" &&
   ! grep -q '^\[[^]]*\]:[ 	]' "$T/repo/dist/release-notes.md"; then
  notes=NOTES-OK
fi
check_val "release notes for [$v] are non-empty without headings or link footers" "^NOTES-OK$" "$notes"

mkrepo "$T/repo_110"
out110=$(cd "$T/repo_110" && sh scripts/build_bundle.sh 1.1.0 2>&1); rc110=$?
notes110="FAIL rc=$rc110 $(printf '%s\n' "$out110" | head -1)"
if [ "$rc110" -eq 0 ] &&
   grep -Fq 'qstats.q' "$T/repo_110/dist/release-notes.md" &&
   grep -Fq 'src/load.q' "$T/repo_110/dist/release-notes.md" &&
   ! grep -q '^## ' "$T/repo_110/dist/release-notes.md" &&
   ! grep -q '^\[[^]]*\]:[ 	]' "$T/repo_110/dist/release-notes.md"; then
  notes110=NOTES-OK
fi
check_val "release notes for explicit 1.1.0 contain expected highlights" "^NOTES-OK$" "$notes110"

(cd "$T/repo" && sh scripts/build_bundle.sh >"$T/noarg.out" 2>&1); rc=$?
noarg_ok="FAIL rc=$rc $(head -1 "$T/noarg.out")"
[ "$rc" -ne 0 ] && grep -q 'usage:' "$T/noarg.out" && noarg_ok=OK
check_val "build_bundle.sh fails with usage on missing version argument" "^OK$" "$noarg_ok"

(cd "$T/repo" && sh scripts/build_bundle.sh "$v" extra >"$T/extraarg.out" 2>&1); rc=$?
extraarg_ok="FAIL rc=$rc $(head -1 "$T/extraarg.out")"
[ "$rc" -ne 0 ] && grep -q 'usage:' "$T/extraarg.out" && extraarg_ok=OK
check_val "build_bundle.sh fails with usage on extra positional argument" "^OK$" "$extraarg_ok"

(cd "$T/repo" && sh scripts/build_bundle.sh --help >"$T/helparg.out" 2>&1); rc=$?
helparg_ok="FAIL rc=$rc $(head -1 "$T/helparg.out")"
[ "$rc" -ne 0 ] && grep -q 'usage:' "$T/helparg.out" && helparg_ok=OK
check_val "build_bundle.sh fails with usage on --help" "^OK$" "$helparg_ok"

(cd "$T/repo" && sh scripts/build_bundle.sh 9.9.9 >"$T/rej.out" 2>&1); rc=$?
check_val "build_bundle.sh exits 1 for a version missing from CHANGELOG.md" "^rc=1 CHANGELOG\.md has no \[9\.9\.9\] section" "rc=$rc $(cat "$T/rej.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh v1.1.0 >"$T/badver.out" 2>&1); rc=$?
check_val "build_bundle.sh rejects invalid version v1.1.0" "^rc=1 invalid version: v1\.1\.0$" "rc=$rc $(cat "$T/badver.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh '1.1.0/bad' >"$T/badslash.out" 2>&1); rc=$?
check_val "build_bundle.sh rejects version with invalid trailing char" "^rc=1 invalid version: 1\.1\.0/bad$" "rc=$rc $(cat "$T/badslash.out")"
(cd "$T/repo" && sh scripts/build_bundle.sh '1.1..' >"$T/wild.out" 2>&1); rc=$?
check_val "build_bundle.sh rejects regex wildcard version 1.1.." "^rc=1 CHANGELOG\.md has no \[1\.1\.\.\] section$" "rc=$rc $(cat "$T/wild.out")"

mkrepo "$T/repo_nomod"
: > "$T/repo_nomod/src/load.q"
(cd "$T/repo_nomod" && sh scripts/build_bundle.sh "$v" >"$T/nomod.out" 2>&1); rc=$?
check_val "build_bundle.sh rejects empty src/load.q" "^rc=1 no module names found in src/load\.q$" "rc=$rc $(cat "$T/nomod.out")"

mkrepo "$T/repo_missmod"
rm "$T/repo_missmod/src/tests.q"
(cd "$T/repo_missmod" && sh scripts/build_bundle.sh "$v" >"$T/missmod.out" 2>&1); rc=$?
check_val "build_bundle.sh rejects missing module src/tests.q" "^rc=1 missing module: src/tests\.q$" "rc=$rc $(cat "$T/missmod.out")"

mkrepo "$T/repo_ml"
awk 'index($0, "ms:(") {
  line = $0
  sub(/";"/, "\";\n      / comment \"ignored.q\"\n      \"", line)
  sub(/";"/, "\";\n      \"", line)
  print line
  next
} { print }' "$T/repo_ml/src/load.q" > "$T/repo_ml/src/load.q.tmp" && mv "$T/repo_ml/src/load.q.tmp" "$T/repo_ml/src/load.q"
ml_out=$(cd "$T/repo_ml" && sh scripts/build_bundle.sh "$v" 2>&1); rcml=$?
ml_ok="FAIL rc=$rcml $(printf '%s\n' "$ml_out" | head -1)"
[ "$rcml" -eq 0 ] && [ -s "$T/repo_ml/dist/qstats.q" ] && ! grep -Eq '^/ ---- src/ignored\.q$' "$T/repo_ml/dist/qstats.q" && ml_ok=OK
check_val "build_bundle.sh extracts multi-line ms:(...) manifest from src/load.q" "^OK$" "$ml_ok"

mkrepo "$T/repo_extra"
printf '/ extra module\n' > "$T/repo_extra/src/extra.q"
extra_out=$(cd "$T/repo_extra" && sh scripts/build_bundle.sh "$v" 2>&1); rcextra=$?
extra_ok="FAIL rc=$rcextra $(printf '%s\n' "$extra_out" | head -1)"
[ "$rcextra" -ne 0 ] && printf '%s\n' "$extra_out" | grep -q 'manifest does not match' && extra_ok=OK
check_val "build_bundle.sh rejects unlisted src/extra.q module" "^OK$" "$extra_ok"

mkdir -p "$T/nosleep"
printf '#!/bin/sh\nexit 0\n' > "$T/nosleep/sleep"
chmod +x "$T/nosleep/sleep"
mkrepo "$T/repo_lock"
mkdir -p "$T/repo_lock/dist/.lock"
lock_out=$(cd "$T/repo_lock" && PATH="$T/nosleep:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rclock=$?
lock_ok="FAIL rc=$rclock lock=$([ -d "$T/repo_lock/dist/.lock" ] && echo held || echo gone) out=$lock_out"
[ "$rclock" -eq 1 ] && printf '%s\n' "$lock_out" | grep -Fq 'dist/.lock is held by another build' && [ -d "$T/repo_lock/dist/.lock" ] && lock_ok=OK
check_val "build_bundle.sh aborts when dist/.lock is held and preserves foreign lock" "^OK$" "$lock_ok"

mkrepo "$T/repo_stale"
mkdir -p "$T/repo_stale/dist/.lock"
printf '999999\n' > "$T/repo_stale/dist/.lock/pid"
stale_out=$(cd "$T/repo_stale" && sh scripts/build_bundle.sh "$v" 2>&1); rcstale=$?
stale_ok="FAIL rc=$rcstale dist=$(list_dir "$T/repo_stale/dist") $(printf '%s\n' "$stale_out" | head -1)"
[ "$rcstale" -eq 0 ] && [ -s "$T/repo_stale/dist/qstats.q" ] && no_tmp_dirs "$T/repo_stale/dist" && stale_ok=OK
check_val "build_bundle.sh reclaims stale dead-PID dist/.lock" "^OK$" "$stale_ok"

empty_v=999999.0.0
! grep -Fq "## [$empty_v]" "$T/repo/CHANGELOG.md" || exit 1
mkrepo "$T/repo_empty"
V=$empty_v awk '!done && /^## \[/ { print "## [" ENVIRON["V"] "]"; print ""; done = 1 } { print }' "$T/repo_empty/CHANGELOG.md" > "$T/repo_empty/CHANGELOG.md.tmp" && mv "$T/repo_empty/CHANGELOG.md.tmp" "$T/repo_empty/CHANGELOG.md"
(cd "$T/repo_empty" && sh scripts/build_bundle.sh "$empty_v" >"$T/empty.out" 2>&1); rc=$?
check_val "build_bundle.sh rejects empty CHANGELOG.md section" "^rc=1 CHANGELOG\.md \[999999\.0\.0\] section is empty$" "rc=$rc $(cat "$T/empty.out")"

mkrepo "$T/repo_100"
out100=$(cd "$T/repo_100" && sh scripts/build_bundle.sh 1.0.0 2>&1); rc100=$?
leak=OK
if [ "$rc100" -ne 0 ] || grep -q '^\[[^]]*\]:[ 	]' "$T/repo_100/dist/release-notes.md" 2>/dev/null; then
  leak="FAIL rc=$rc100 $(printf '%s\n' "$out100" | head -1)"
fi
check_val "build_bundle.sh 1.0.0 omits footer link references from release-notes.md" "^OK$" "$leak"

mkrepo "$T/repo_atom"
mkdir -p "$T/repo_atom/dist"
printf '/ sentinel bundle\n' > "$T/repo_atom/dist/qstats.q"
rm "$T/repo_atom/LICENSE"
outatom=$(cd "$T/repo_atom" && sh scripts/build_bundle.sh "$v" 2>&1); rcatom=$?
atom="FAIL rc=$rcatom dist=$(list_dir "$T/repo_atom/dist") $(printf '%s\n' "$outatom" | head -1)"
[ "$rcatom" -ne 0 ] && [ "$(cat "$T/repo_atom/dist/qstats.q")" = "/ sentinel bundle" ] && [ "$(ls -A "$T/repo_atom/dist")" = "qstats.q" ] && atom=PRESERVED
check_val "build_bundle.sh fails atomically mid-stage without corrupting dist/qstats.q or leaving stage dir" "^PRESERVED$" "$atom"

mkrepo "$T/repo_rollback"
mkdir -p "$T/repo_rollback/dist" "$T/failmv"
printf '/ sentinel bundle\n' > "$T/repo_rollback/dist/qstats.q"
real_mv=$(command -v mv)
cat <<'EOF' > "$T/failmv/mv"
#!/bin/sh
case "$2" in
  dist/release-notes.md) exit 1 ;;
esac
exec "$REAL_MV" "$@"
EOF
chmod +x "$T/failmv/mv"
rb_out=$(cd "$T/repo_rollback" && REAL_MV="$real_mv" PATH="$T/failmv:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rcrb=$?
rb_ok="FAIL rc=$rcrb dist=$(list_dir "$T/repo_rollback/dist") $(printf '%s\n' "$rb_out" | head -1)"
[ "$rcrb" -ne 0 ] && [ "$(cat "$T/repo_rollback/dist/qstats.q")" = "/ sentinel bundle" ] && [ "$(ls -A "$T/repo_rollback/dist")" = "qstats.q" ] && rb_ok=OK
check_val "build_bundle.sh rolls back dist/ on mid-publish failure" "^OK$" "$rb_ok"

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
check_val "build_bundle.sh exits 143 and cleans stage dir on SIGTERM" "^OK$" "$sig_ok"

mkrepo "$T/repo_nonl"
tr -d '\n' < "$T/repo_nonl/LICENSE" > "$T/repo_nonl/LICENSE.tmp" && mv "$T/repo_nonl/LICENSE.tmp" "$T/repo_nonl/LICENSE"
(cd "$T/repo_nonl" && sh scripts/build_bundle.sh "$v" >/dev/null 2>&1)
main "$T/nonl.q" "$T/repo_nonl/dist/qstats.q"
check_exact "bundle built with LICENSE lacking trailing newline prints SMOKE OK" "$T/other" "SMOKE OK" q_clean q "$T/nonl.q" -q

mkrepo "$T/repo_cmt"
{
  printf '/ system each "l " ("load.q";"example.q")\n'
  awk 'index($0, "system each \"l \"") { print $0 " / see \"inline.q\""; next } { print }' "$T/repo_cmt/src/load.q"
} > "$T/repo_cmt/src/load.q.tmp" && mv "$T/repo_cmt/src/load.q.tmp" "$T/repo_cmt/src/load.q"
cmt_out=$(cd "$T/repo_cmt" && sh scripts/build_bundle.sh "$v" 2>&1); rccmt=$?
inlined="FAIL rc=$rccmt $(printf '%s\n' "$cmt_out" | head -1)"
[ "$rccmt" -eq 0 ] && [ -s "$T/repo_cmt/dist/qstats.q" ] && ! grep -Eq '^/ ---- src/(load|example|inline)\.q$' "$T/repo_cmt/dist/qstats.q" && inlined=OK
check_val "build_bundle.sh ignores quoted .q names in src/load.q comments" "^OK$" "$inlined"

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
check_val "build_bundle.sh extracts exact section preserving in-section links and stopping at unbracketed ## headings" "^OK$" "$cl_ok"

mkrepo "$T/repo_cl_edge"
cat <<'EOF' | awk '{ printf "%s\r\n", $0 }' > "$T/repo_cl_edge/CHANGELOG.md"
# Changelog

## [1.1.0] - 2026-12-25

```md
## Not a heading
```

See [14].

[14]: https://example.com/14

More details.

[1.1.0]: https://example.com/v1.1.0
EOF
cat <<'EOF' > "$T/want_cl_edge.md"

```md
## Not a heading
```

See [14].

[14]: https://example.com/14

More details.
EOF
cle_out=$(cd "$T/repo_cl_edge" && sh scripts/build_bundle.sh 1.1.0 2>&1); rccle=$?
cle_ok="FAIL rc=$rccle $(printf '%s\n' "$cle_out" | head -1)"
if [ "$rccle" -eq 0 ] && cmp -s "$T/want_cl_edge.md" "$T/repo_cl_edge/dist/release-notes.md"; then
  cle_ok=OK
fi
check_val "build_bundle.sh handles fenced headings, in-section numeric refs, and CRLF in CHANGELOG.md" "^OK$" "$cle_ok"

mkrepo "$T/repo_cl_dup"
cat <<'EOF' > "$T/repo_cl_dup/CHANGELOG.md"
# Changelog

## [1.1.0] - 2026-12-25
First entry.

## [1.1.0] - 2026-12-26
Duplicate entry.
EOF
dup_out=$(cd "$T/repo_cl_dup" && sh scripts/build_bundle.sh 1.1.0 2>&1); rcdup=$?
dup_ok="FAIL rc=$rcdup $(printf '%s\n' "$dup_out" | head -1)"
[ "$rcdup" -eq 1 ] && printf '%s\n' "$dup_out" | grep -Fq 'CHANGELOG.md has duplicate [1.1.0] sections' && dup_ok=OK
check_val "build_bundle.sh rejects duplicate version sections in CHANGELOG.md" "^OK$" "$dup_ok"

mkrepo "$T/repo_symdist"
mkdir -p "$T/sym_target"
ln -s "$T/sym_target" "$T/repo_symdist/dist"
sd_out=$(cd "$T/repo_symdist" && sh scripts/build_bundle.sh "$v" 2>&1); rcsd=$?
sd_ok="FAIL rc=$rcsd $(printf '%s\n' "$sd_out" | head -1)"
[ "$rcsd" -ne 0 ] && [ -z "$(ls -A "$T/sym_target")" ] && sd_ok=OK
check_val "build_bundle.sh rejects symlinked dist directory" "^OK$" "$sd_ok"

mkrepo "$T/repo_symlic"
mv "$T/repo_symlic/LICENSE" "$T/lic_real"
ln -s "$T/lic_real" "$T/repo_symlic/LICENSE"
sl_out=$(cd "$T/repo_symlic" && sh scripts/build_bundle.sh "$v" 2>&1); rcsl=$?
sl_ok="FAIL rc=$rcsl $(printf '%s\n' "$sl_out" | head -1)"
[ "$rcsl" -ne 0 ] && [ ! -e "$T/repo_symlic/dist/qstats.q" ] && sl_ok=OK
check_val "build_bundle.sh rejects symlinked LICENSE" "^OK$" "$sl_ok"

mkdir -p "$T/fakegit" "$T/failgit"
cat <<'EOF' > "$T/fakegit/git"
#!/bin/sh
case "$*" in
  *"--short=7"*) echo deadbee ;;
  *) echo badargs ;;
esac
EOF
printf '#!/bin/sh\nexit 128\n' > "$T/failgit/git"
chmod +x "$T/fakegit/git" "$T/failgit/git"

mkrepo "$T/repo_nogit"
nogit_out=$(cd "$T/repo_nogit" && PATH="$T/fakegit:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rcnogit=$?
nogit_hdr=$(head -1 "$T/repo_nogit/dist/qstats.q" 2>/dev/null)
nogit_ok="FAIL rc=$rcnogit hdr=$nogit_hdr out=$(printf '%s\n' "$nogit_out" | head -1)"
case "$nogit_hdr" in
  *"(commit unknown)"*) [ "$rcnogit" -eq 0 ] && nogit_ok=OK ;;
esac
check_val "build_bundle.sh stamps commit unknown when repo root has no .git" "^OK$" "$nogit_ok"

mkrepo "$T/repo_git"
touch "$T/repo_git/.git"
git_out=$(cd "$T/repo_git" && PATH="$T/fakegit:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rcgit=$?
git_hdr=$(head -1 "$T/repo_git/dist/qstats.q" 2>/dev/null)
git_ok="FAIL rc=$rcgit hdr=$git_hdr out=$(printf '%s\n' "$git_out" | head -1)"
case "$git_hdr" in
  *"(commit deadbee)"*) [ "$rcgit" -eq 0 ] && git_ok=OK ;;
esac
check_val "build_bundle.sh stamps 7-char git SHA when .git is present" "^OK$" "$git_ok"

rm -rf "$T/repo_git/dist"
fgit_out=$(cd "$T/repo_git" && PATH="$T/failgit:$PATH" sh scripts/build_bundle.sh "$v" 2>&1); rcfgit=$?
fgit_hdr=$(head -1 "$T/repo_git/dist/qstats.q" 2>/dev/null)
fgit_ok="FAIL rc=$rcfgit hdr=$fgit_hdr out=$(printf '%s\n' "$fgit_out" | head -1)"
case "$fgit_hdr" in
  *"(commit unknown)"*) [ "$rcfgit" -eq 0 ] && fgit_ok=OK ;;
esac
check_val "build_bundle.sh falls back to commit unknown when git fails" "^OK$" "$fgit_ok"

mkrepo "$T/repo_dir"
mkdir -p "$T/repo_dir/dist/release-notes.md"
printf '/ sentinel bundle\n' > "$T/repo_dir/dist/qstats.q"
dir_out=$(cd "$T/repo_dir" && sh scripts/build_bundle.sh "$v" 2>&1); rcdir=$?
dir_ok="FAIL rc=$rcdir dist=$(list_dir "$T/repo_dir/dist") out=$(printf '%s\n' "$dir_out" | head -1)"
if [ "$rcdir" -ne 0 ] && [ ! -e "$T/repo_dir/dist/release-notes.md/release-notes.md" ] && [ "$(cat "$T/repo_dir/dist/qstats.q")" = "/ sentinel bundle" ] && no_tmp_dirs "$T/repo_dir/dist"; then
  dir_ok=OK
fi
check_val "build_bundle.sh fails cleanly if a dist target is a directory" "^OK$" "$dir_ok"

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
check_val "build_bundle.sh serializes concurrent builds without corrupting bundle, notes, checksums, or locks" "^OK$" "$conc_ok"

mkrepo "$T/repo_pipe"
mkdir -p "$T/repo_pipe/.git" "$T/repo_pipe/dist" "$T/pipebin"
printf '/ sentinel bundle\n' > "$T/repo_pipe/dist/qstats.q"
cat <<'EOF' > "$T/pipebin/git"
#!/bin/sh
kill -PIPE "$(cat "$SIG_PID_FILE")"
EOF
chmod +x "$T/pipebin/git"
pipe_pre_out=$(cd "$T/repo_pipe" && PATH="$T/pipebin:$PATH" SIG_PID_FILE="$T/pipe_pre.pid" sh "$T/run_sig.sh" "$v" 2>&1); pipe_pre_rc=$?
pipe_pre_ok="FAIL rc=$pipe_pre_rc dist=$(list_dir "$T/repo_pipe/dist") out=$pipe_pre_out"
if [ "$pipe_pre_rc" -eq 141 ] && [ -z "$pipe_pre_out" ] && [ "$(cat "$T/repo_pipe/dist/qstats.q")" = "/ sentinel bundle" ] && [ "$(ls -A "$T/repo_pipe/dist")" = "qstats.q" ] && no_tmp_dirs "$T/repo_pipe/dist"; then
  pipe_pre_ok=OK
fi
check_val "build_bundle.sh exits 141 and cleans staging and lock dirs on pre-publish SIGPIPE" "^OK$" "$pipe_pre_ok"

mkrepo "$T/repo_pipe_post"
mkdir -p "$T/pipewc"
cat <<'EOF' > "$T/pipewc/wc"
#!/bin/sh
kill -PIPE "$(cat "$SIG_PID_FILE")"
echo 0
EOF
chmod +x "$T/pipewc/wc"
pipe_post_out=$(cd "$T/repo_pipe_post" && PATH="$T/pipewc:$PATH" SIG_PID_FILE="$T/pipe_post.pid" sh "$T/run_sig.sh" "$v" 2>&1); pipe_post_rc=$?
pipe_post_ok="FAIL rc=$pipe_post_rc dist=$(list_dir "$T/repo_pipe_post/dist") out=$pipe_post_out"
if [ "$pipe_post_rc" -eq 141 ] && [ -s "$T/repo_pipe_post/dist/qstats.q" ] && no_tmp_dirs "$T/repo_pipe_post/dist"; then
  pipe_post_ok=OK
fi
check_val "build_bundle.sh exits 141, cleans lock dir, and keeps bundle on post-publish SIGPIPE" "^OK$" "$pipe_post_ok"

cp "$T/repo/dist/qstats.q" "$T/b/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/qh/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/qh sp/" 2>/dev/null; cp "$T/repo/dist/qstats.q" "$T/sp ace/lib/" 2>/dev/null
main "$T/b_abs.q" "$T/b/qstats.q"
check_exact "bundle: absolute path from /" / "SMOKE OK" q_clean q "$T/b_abs.q" -q
main "$T/b_qh.q" qstats.q
check_exact "bundle: QHOME, load qstats.q from an unrelated directory" "$T/other" "SMOKE OK" q_qhome q "$T/b_qh.q" -q
check_exact "bundle: QHOME with space, load qstats.q from /" / "SMOKE OK" env QHOME="$T/qh sp" QLIC="${QLIC:-$QHOME}" q "$T/b_qh.q" -q
main "$T/sp ace/b.q" lib/qstats.q
check_exact "bundle: relative path, space in the working directory" "$T/sp ace" "SMOKE OK" q_clean q b.q -q

echo "== full suite"
src_out=$(cd "$T/repo" && QSTATS_LIB="" q_clean q tests/run_all.q -q </dev/null 2>&1); src_rc=$?
src_line=$(printf '%s\n' "$src_out" | grep 'RESULTS:' || true)
mv "$T/repo/src" "$T/repo/src.hidden" && [ ! -e "$T/repo/src" ] || exit 1
bun_out=$(cd "$T/repo" && QSTATS_LIB="$T/b/qstats.q" q_clean q tests/run_all.q -q </dev/null 2>&1); bun_rc=$?
bun_line=$(printf '%s\n' "$bun_out" | grep 'RESULTS:' || true)

mkdir -p "$T/lite_repo/tests/tieout" "$T/lite_repo/tests/unit" "$T/lite_repo/tests/reference"
for rf in "$W"/tests/reference/*.json; do
  : > "$T/lite_repo/tests/reference/${rf##*/}"
done
cp "$W/tests/run_all.q" "$T/lite_repo/tests/run_all.q"
awk '/^\\l / { print $2 }' "$W/tests/run_all.q" | while IFS= read -r f; do
  : > "$T/lite_repo/$f"
done
printf '.tst.assert_approx["lite";.dist.pnorm[0f;0f;1f];0.5;1e-6];\n' > "$T/lite_repo/tests/unit/test_linalg.q"

mkdir -p "$T/lite_repo/ lead" "$T/lite_repo/lead" "$T/lite_repo/:colon/sp ace" "$T/lite_repo/empty space" "$T/lite_repo/spfile"
cp "$T/b/qstats.q" "$T/lite_repo/ lead/qstats.q"
echo "'decoy" > "$T/lite_repo/lead/qstats.q"
cp "$T/b/qstats.q" "$T/lite_repo/:colon/sp ace/qstats.q"
cp "$T/b/qstats.q" "$T/lite_repo/spfile/ qstats.q"
echo "'decoy" > "$T/lite_repo/spfile/qstats.q"
lead_out=$(cd "$T/lite_repo" && QSTATS_LIB=" lead/qstats.q" q_clean q tests/run_all.q -q </dev/null 2>&1); lead_rc=$?
lead_line=$(printf '%s\n' "$lead_out" | grep 'RESULTS:' || true)
colon_out=$(cd "$T/lite_repo" && QSTATS_LIB=":colon/sp ace/qstats.q" q_clean q tests/run_all.q -q </dev/null 2>&1); colon_rc=$?
colon_line=$(printf '%s\n' "$colon_out" | grep 'RESULTS:' || true)
miss_lib_out=$(cd "$T/lite_repo" && q_qhome QSTATS_LIB="$T/lite_repo/empty space/qstats.q" q tests/run_all.q -q </dev/null 2>&1); miss_lib_rc=$?
miss_lib_ok="FAIL rc=$miss_lib_rc $(printf '%s\n' "$miss_lib_out" | head -1)"
[ "$miss_lib_rc" -ne 0 ] && printf '%s\n' "$miss_lib_out" | grep -q 'No such file or directory' && ! printf '%s\n' "$miss_lib_out" | grep -q 'RESULTS:' && miss_lib_ok=OK
miss_sf_out=$(cd "$T/lite_repo" && q_qhome QSTATS_LIB="qstats.q" q tests/run_all.q -q </dev/null 2>&1); miss_sf_rc=$?
miss_sf_ok="FAIL rc=$miss_sf_rc $(printf '%s\n' "$miss_sf_out" | head -1)"
[ "$miss_sf_rc" -ne 0 ] && printf '%s\n' "$miss_sf_out" | grep -q 'No such file or directory' && ! printf '%s\n' "$miss_sf_out" | grep -q 'RESULTS:' && miss_sf_ok=OK
spfile_out=$(cd "$T/lite_repo" && QSTATS_LIB="$T/lite_repo/spfile/ qstats.q" q_clean q tests/run_all.q -q </dev/null 2>&1); spfile_rc=$?
spfile_ok="FAIL rc=$spfile_rc $(printf '%s\n' "$spfile_out" | head -1)"
[ "$spfile_rc" -ne 0 ] && printf '%s\n' "$spfile_out" | grep -q 'space in filename' && ! printf '%s\n' "$spfile_out" | grep -q 'RESULTS:' && spfile_ok=OK
ghost_lib_out=$(cd "$T/lite_repo" && q_qhome QSTATS_LIB="ghost dir/qstats.q" q tests/run_all.q -q </dev/null 2>&1); ghost_lib_rc=$?
ghost_lib_ok="FAIL rc=$ghost_lib_rc $(printf '%s\n' "$ghost_lib_out" | head -1)"
[ "$ghost_lib_rc" -ne 0 ] && printf '%s\n' "$ghost_lib_out" | grep -q 'No such file or directory' && [ ! -e "$T/lite_repo/ghost dir" ] && ghost_lib_ok=OK
cp "$T/b/qstats.q" "$T/trail /qstats.q"
trail_lib_out=$(cd "$T/lite_repo" && QSTATS_LIB="$T/trail /qstats.q" q_clean q tests/run_all.q -q </dev/null 2>&1); trail_lib_rc=$?
trail_lib_line=$(printf '%s\n' "$trail_lib_out" | grep 'RESULTS:' || true)
trail_lib_ghost=OK; if [ -e "$T/trail" ]; then trail_lib_ghost="FAIL ghost=$T/trail exists"; rm -rf "$T/trail"; fi
tab_lib_dir=$(printf '%s/lite_repo/tab\tdir' "$T")
mkdir -p "$tab_lib_dir"
cp "$T/b/qstats.q" "$tab_lib_dir/qstats.q"
tab_lib_out=$(cd "$T/lite_repo" && QSTATS_LIB="$tab_lib_dir/qstats.q" q_clean q tests/run_all.q -q </dev/null 2>&1); tab_lib_rc=$?
tab_lib_ok="FAIL rc=$tab_lib_rc $(printf '%s\n' "$tab_lib_out" | head -1)"
[ "$tab_lib_rc" -ne 0 ] && printf '%s\n' "$tab_lib_out" | grep -q 'control whitespace in path' && tab_lib_ok=OK
echo "'boom" > "$T/sp ace/broken_bundle.q"
boom_lib_out=$(cd "$T/lite_repo" && QSTATS_LIB="$T/sp ace/broken_bundle.q" q_clean q tests/run_all.q -q </dev/null 2>&1); boom_lib_rc=$?
boom_lib_ok="FAIL rc=$boom_lib_rc $(printf '%s\n' "$boom_lib_out" | head -1)"
[ "$boom_lib_rc" -ne 0 ] && printf '%s\n' "$boom_lib_out" | grep -q 'boom' && ! printf '%s\n' "$boom_lib_out" | grep -q 'RESULTS:' && boom_lib_ok=OK
rm "$T/lite_repo/tests/reference/la_tools.json"
miss_ref_out=$(cd "$T/lite_repo" && QSTATS_LIB="$T/b/qstats.q" q_clean q tests/run_all.q -q </dev/null 2>&1); miss_ref_rc=$?
miss_ref_ok="FAIL rc=$miss_ref_rc $(printf '%s\n' "$miss_ref_out" | head -1)"
[ "$miss_ref_rc" -eq 1 ] && printf '%s\n' "$miss_ref_out" | grep -Fq 'Reference files not found' && ! printf '%s\n' "$miss_ref_out" | grep -q 'RESULTS:' && miss_ref_ok=OK

check_val "suite passes from src/:$src_line" "^rc=0 .*RESULTS: [1-9][0-9][0-9][0-9]* passed, 0 failed" "rc=$src_rc $src_line"
check_val "suite passes against the bundle with src/ hidden:$bun_line" "^rc=0 .*RESULTS: [1-9][0-9][0-9][0-9]* passed, 0 failed" "rc=$bun_rc $bun_line"
check_val "suite passes when QSTATS_LIB has a leading space:$lead_line" "^rc=0 .*RESULTS: 1 passed, 0 failed" "rc=$lead_rc $lead_line"
check_val "suite passes when QSTATS_LIB starts with a colon:$colon_line" "^rc=0 .*RESULTS: 1 passed, 0 failed" "rc=$colon_rc $colon_line"
check_val "suite fails when QSTATS_LIB in space dir is missing (does not fall back to QHOME)" "^OK$" "$miss_lib_ok"
check_val "suite fails when space-free QSTATS_LIB is missing (does not fall back to QHOME)" "^OK$" "$miss_sf_ok"
check_val "suite rejects QSTATS_LIB with space in filename" "^OK$" "$spfile_ok"
check_val "suite fails when QSTATS_LIB is in missing space dir and does not create it" "^OK$" "$ghost_lib_ok"
check_val "suite rejects QSTATS_LIB containing control whitespace" "^OK$" "$tab_lib_ok"
check_val "suite fails when QSTATS_LIB in space dir errors during load" "^OK$" "$boom_lib_ok"
check_val "suite fails when a reference fixture is missing" "^OK$" "$miss_ref_ok"
check_val "suite passes when QSTATS_LIB is in trailing-space dir:$trail_lib_line" "^rc=0 .*RESULTS: 1 passed, 0 failed" "rc=$trail_lib_rc $trail_lib_line"
check_val "suite with trailing-space QSTATS_LIB creates no ghost directory" "^OK$" "$trail_lib_ghost"
printf '%s\n' "$src_out" | grep '^  PASS: ' > "$T/src.passes" || true
printf '%s\n' "$bun_out" | grep '^  PASS: ' > "$T/bun.passes" || true
same="FAIL src='$src_line' bun='$bun_line'"
if [ -n "$src_line" ] && [ "$src_line" = "$bun_line" ] && [ -s "$T/src.passes" ] && cmp -s "$T/src.passes" "$T/bun.passes"; then
  same=SAME
fi
check_val "bundle and src/ run the same tests" "^SAME$" "$same"

if [ -n "${PEACHQ_Q:-}" ]; then
  echo "== PeachQ module entry"
  pq_out=$(cd "$W" && env PEACHQ_Q="$PEACHQ_Q" sh "$W/tests/packaging/run_peachq.sh" </dev/null 2>&1); pq_rc=$?
  if [ "$pq_rc" -eq 0 ] && printf '%s\n' "$pq_out" | grep -q -- "^PEACHQ PACKAGING: [1-9][0-9][0-9]* passed, 0 failed$"; then
    pass=$((pass+1)); echo "  PASS: run_peachq.sh passes"
  else
    fail=$((fail+1)); echo "  FAIL: run_peachq.sh passes (rc=$pq_rc)"
    if printf '%s\n' "$pq_out" | grep -Eq '^(  FAIL:|PEACHQ PACKAGING:)'; then
      printf '%s\n' "$pq_out" | grep -E '^(  FAIL:|        |PEACHQ PACKAGING:)' | sed 's/^/        /'
    else
      printf '%s\n' "$pq_out" | sed 's/^/        /'
    fi
  fi
fi

echo "PACKAGING: $pass passed, $fail failed"
[ "$fail" -eq 0 ]
