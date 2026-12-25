#!/bin/sh
# Build the release files into dist/: qstats.q (every src/ module in one file),
# qstats.q.sha256 and release-notes.md (the version's CHANGELOG.md section).
# Usage: scripts/build_bundle.sh <version>     e.g. scripts/build_bundle.sh 1.1.0
# The GitHub release of tag v<version> carries the first two files:
#   gh release create v<version> dist/qstats.q dist/qstats.q.sha256 \
#     --verify-tag --notes-file dist/release-notes.md
set -eu
v=${1:?usage: scripts/build_bundle.sh <version>}
cd "$(dirname "$0")/.."
grep -q "^## \[$v\]" CHANGELOG.md || { echo "CHANGELOG.md has no [$v] section" >&2; exit 1; }
mods=$(grep -o '"[a-z_]*\.q"' src/load.q | tr -d '"')
[ -n "$mods" ] || { echo "no module names found in src/load.q" >&2; exit 1; }
commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
mkdir -p dist
{
  echo "/ qstats $v (commit $commit): single-file bundle of src/, built by scripts/build_bundle.sh"
  echo "/ https://github.com/jsogarro/qstats"
  echo "/"; cat LICENSE; printf '\\\n'
  for m in $mods; do echo "/ ---- src/$m"; cat "src/$m"; done
} > dist/qstats.q
awk -v h="## [$v]" '/^## \[/{p=index($0,h)==1;next} p' CHANGELOG.md > dist/release-notes.md
(cd dist && if command -v sha256sum >/dev/null; then sha256sum qstats.q; else shasum -a 256 qstats.q; fi > qstats.q.sha256)
echo "built dist/qstats.q ($(wc -l < dist/qstats.q | tr -d ' ') lines)"
