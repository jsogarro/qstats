#!/bin/sh
# Build the release files into dist/: qstats.q (every src/ module in one file),
# qstats.q.sha256 and release-notes.md (the version's CHANGELOG.md section).
# Usage: scripts/build_bundle.sh <version>     e.g. scripts/build_bundle.sh 1.1.0
# Cut the GitHub release of tag v<version> as a draft first, check the page, then publish:
#   gh release create v<version> dist/qstats.q dist/qstats.q.sha256 \
#     --verify-tag --draft --title "qstats <version>" --notes-file dist/release-notes.md
#   gh release edit v<version> --draft=false
set -eu
v=${1:?usage: scripts/build_bundle.sh <version>}
case $v in
  ''|[!0-9]*|*[!0-9A-Za-z._-]*)
    echo "invalid version: $v" >&2; exit 1 ;;
esac
unset CDPATH
cd "$(dirname "$0")/.."
mods=$(awk '
  /^[[:space:]]*\// { next }
  { sub(/[[:space:]]\/.*/, "") }
  index($0, "system each \"l \"") {
    s = $0
    while (match(s, /"[A-Za-z0-9_-]+\.q"/)) {
      print substr(s, RSTART + 1, RLENGTH - 2)
      s = substr(s, RSTART + RLENGTH)
    }
  }
' src/load.q)
[ -n "$mods" ] || { echo "no module names found in src/load.q" >&2; exit 1; }
for m in $mods; do
  [ -f "src/$m" ] || { echo "missing module: src/$m" >&2; exit 1; }
done
mkdir -p dist
lock=dist/.lock
lock_held=0
stage=
cleanup() {
  [ -n "$stage" ] && rm -rf "$stage"
  [ "$lock_held" -eq 1 ] && rmdir "$lock" 2>/dev/null || true
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP
trap 'exit 141' PIPE
tries=0
while ! mkdir "$lock" 2>/dev/null; do
  tries=$((tries + 1))
  if [ "$tries" -ge 100 ]; then
    echo "dist/.lock is held by another build" >&2
    exit 1
  fi
  sleep 0.1 2>/dev/null || sleep 1
done
lock_held=1
for f in qstats.q qstats.q.sha256 release-notes.md; do
  if [ -d "dist/$f" ]; then
    echo "dist/$f is a directory" >&2
    exit 1
  fi
done
stage=$(mktemp -d dist/.stage.XXXXXX)
rc=0
V=$v awk '
  BEGIN { h = "## [" ENVIRON["V"] "]"; p = 0; found = 0; nonempty = 0 }
  /^## / {
    if ($0 == h || index($0, h " ") == 1) { p = 1; found = 1 }
    else { p = 0 }
    next
  }
  /^\[(Unreleased|[0-9][^]]*)\]:[[:space:]]/ { p = 0; next }
  p {
    print
    if ($0 ~ /[^[:space:]]/) nonempty = 1
  }
  END {
    if (!found) exit 2
    if (!nonempty) exit 3
  }
' CHANGELOG.md > "$stage/release-notes.md" || rc=$?
if [ "$rc" -eq 2 ]; then echo "CHANGELOG.md has no [$v] section" >&2; exit 1; fi
if [ "$rc" -eq 3 ]; then echo "CHANGELOG.md [$v] section is empty" >&2; exit 1; fi
if [ "$rc" -ne 0 ]; then exit "$rc"; fi
if [ -e .git ]; then
  commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
else
  commit=unknown
fi
{
  echo "/ qstats $v (commit $commit): single-file bundle of src/, built by scripts/build_bundle.sh"
  echo "/ https://github.com/jsogarro/qstats"
  echo "/"
  awk 1 LICENSE
  printf '\\\n'
  for m in $mods; do
    echo "/ ---- src/$m"
    awk 1 "src/$m"
  done
} > "$stage/qstats.q"
(cd "$stage" && if command -v sha256sum >/dev/null 2>&1; then sha256sum qstats.q; else shasum -a 256 qstats.q; fi > qstats.q.sha256)
mv "$stage/qstats.q" dist/qstats.q
mv "$stage/qstats.q.sha256" dist/qstats.q.sha256
mv "$stage/release-notes.md" dist/release-notes.md
rmdir "$stage"
stage=
echo "built dist/qstats.q ($(wc -l < dist/qstats.q | tr -d ' ') lines)"
