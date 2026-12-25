#!/bin/sh
# Build the release files into dist/: qstats.q (every src/ module in one file),
# qstats.q.sha256 and release-notes.md (the version's CHANGELOG.md section).
# Usage: scripts/build_bundle.sh <version>     e.g. scripts/build_bundle.sh 1.1.0
# Cut the GitHub release of tag v<version> as a draft first, check the page, then publish:
#   gh release create v<version> dist/qstats.q dist/qstats.q.sha256 \
#     --verify-tag --draft --title "qstats <version>" --notes-file dist/release-notes.md
#   gh release edit v<version> --draft=false
set -eu
if [ "$#" -ne 1 ] || [ "$1" = "-h" ] || [ "$1" = "--help" ]; then
  echo "usage: scripts/build_bundle.sh <version>" >&2
  exit 1
fi
v=$1
case $v in
  [!0-9]*|*[!0-9A-Za-z._-]*)
    echo "invalid version: $v" >&2; exit 1 ;;
esac
unset CDPATH
cd "$(dirname "$0")/.."
for f in LICENSE CHANGELOG.md src/load.q; do
  if [ -L "$f" ]; then
    echo "symlinked input: $f" >&2
    exit 1
  fi
  if [ ! -f "$f" ]; then
    echo "missing input: $f" >&2
    exit 1
  fi
done
mods_rc=0
mods=$(awk '
  /^[ \t]*\// { next }
  { sub(/[ \t]\/.*/, "") }
  !in_ms && match($0, /(^|[^A-Za-z0-9_.])ms:[ \t]*\(/) {
    in_ms = 1
    s = substr($0, RSTART + RLENGTH)
  }
  in_ms {
    if (!seen_line) {
      seen_line = 1
    } else {
      s = $0
    }
    end = index(s, ")")
    if (end > 0) {
      s = substr(s, 1, end - 1)
      in_ms = 0
      done = 1
    }
    while (match(s, /"[A-Za-z0-9_-]+\.q"/)) {
      print substr(s, RSTART + 1, RLENGTH - 2)
      s = substr(s, RSTART + RLENGTH)
    }
    if (done) exit 0
  }
  END {
    if (in_ms) exit 2
  }
' src/load.q) || mods_rc=$?
if [ "$mods_rc" -ne 0 ]; then
  echo "unterminated module list in src/load.q" >&2
  exit 1
fi
[ -n "$mods" ] || { echo "no module names found in src/load.q" >&2; exit 1; }
dup_mods=$(printf '%s\n' "$mods" | LC_ALL=C sort | uniq -d)
if [ -n "$dup_mods" ]; then
  echo "duplicate module in src/load.q: $dup_mods" >&2
  exit 1
fi
for m in $mods; do
  if [ -L "src/$m" ]; then
    echo "symlinked module: src/$m" >&2
    exit 1
  fi
  if [ ! -f "src/$m" ]; then
    echo "missing module: src/$m" >&2
    exit 1
  fi
done
src_mods=$(
  for p in src/*.q; do
    [ -e "$p" ] || [ -L "$p" ] || continue
    b=${p#src/}
    [ "$b" = "load.q" ] && continue
    printf '%s\n' "$b"
  done | LC_ALL=C sort
)
sorted_mods=$(printf '%s\n' "$mods" | LC_ALL=C sort)
if [ "$sorted_mods" != "$src_mods" ]; then
  echo "src/load.q manifest does not match src/*.q" >&2
  exit 1
fi
if [ -L dist ]; then
  echo "dist is a symlink" >&2
  exit 1
fi
if [ -e dist ] && [ ! -d dist ]; then
  echo "dist is not a directory" >&2
  exit 1
fi
mkdir -p dist
lock=dist/.lock
lock_held=0
stage=
published=0
cleanup() {
  if [ -n "$stage" ]; then
    if [ "$published" -eq 0 ] && [ -d "$stage/.prev" ]; then
      for _f in qstats.q qstats.q.sha256 release-notes.md; do
        if [ -e "$stage/.prev/$_f" ]; then
          mv "$stage/.prev/$_f" "dist/$_f" 2>/dev/null || true
        elif [ -e "$stage/.prev/$_f.absent" ]; then
          rm -f "dist/$_f" 2>/dev/null || true
        fi
      done
    fi
    rm -rf "$stage"
  fi
  if [ "$lock_held" -eq 1 ]; then
    rm -f "$lock/pid" 2>/dev/null || true
    rmdir "$lock" 2>/dev/null || true
  fi
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
trap 'exit 129' HUP
trap 'exit 141' PIPE
subsec_sleep=0
if sleep 0.01 2>/dev/null; then
  subsec_sleep=1
fi
max_tries=5
if [ "$subsec_sleep" -eq 1 ]; then
  max_tries=50
fi
tries=0
while :; do
  if mkdir "$lock" 2>/dev/null; then
    lock_held=1
    printf '%s\n' "$$" > "$lock/pid" 2>/dev/null || true
    break
  fi
  if [ -f "$lock/pid" ] && [ ! -L "$lock/pid" ]; then
    pid=$(cat "$lock/pid" 2>/dev/null || true)
    case $pid in
      ''|*[!0-9]*) ;;
      *)
        kill_err=$(LC_ALL=C kill -0 "$pid" 2>&1) || {
          case $kill_err in
            *[Pp]erm*) ;;
            *)
              rm -f "$lock/pid" 2>/dev/null || true
              if rmdir "$lock" 2>/dev/null; then
                tries=$((tries + 1))
                [ "$tries" -lt "$max_tries" ] && continue
              fi
              ;;
          esac
        }
        ;;
    esac
  fi
  tries=$((tries + 1))
  if [ "$tries" -ge "$max_tries" ]; then
    echo "dist/.lock is held by another build" >&2
    exit 1
  fi
  if [ "$subsec_sleep" -eq 1 ]; then
    sleep 0.1
  else
    sleep 1
  fi
done
for f in qstats.q qstats.q.sha256 release-notes.md; do
  if [ -L "dist/$f" ]; then
    echo "dist/$f is a symlink" >&2
    exit 1
  fi
  if [ -d "dist/$f" ]; then
    echo "dist/$f is a directory" >&2
    exit 1
  fi
done
if [ -e "dist/.stage.$$" ] || [ -L "dist/.stage.$$" ]; then
  echo "dist/.stage.$$ already exists" >&2
  exit 1
fi
stage="dist/.stage.$$"
mkdir -m 0700 "$stage"
rc=0
V=$v awk '
  BEGIN {
    h = "## [" ENVIRON["V"] "]"
    p = 0; found = 0; dup = 0; fence = ""; n = 0
  }
  { sub(/\r$/, "") }
  {
    if (fence == "") {
      if ($0 ~ /^[ \t]*```/ || $0 ~ /^[ \t]*~~~/) {
        s = $0
        sub(/^[ \t]+/, "", s)
        ch = substr(s, 1, 1)
        fl = 0
        while (substr(s, fl + 1, 1) == ch) fl++
        rest = substr(s, fl + 1)
        if (ch == "~" || index(rest, "`") == 0) {
          fence = substr(s, 1, fl)
        }
        if (p) lines[++n] = $0
        next
      }
    } else {
      s = $0
      sub(/^[ \t]+/, "", s)
      sub(/[ \t]+$/, "", s)
      ch = substr(fence, 1, 1)
      fl = length(fence)
      if (length(s) >= fl) {
        ok = 1
        for (i = 1; i <= length(s); i++) {
          if (substr(s, i, 1) != ch) { ok = 0; break }
        }
        if (ok) fence = ""
      }
      if (p) lines[++n] = $0
      next
    }
  }
  /^## / {
    if ($0 == h || index($0, h " ") == 1) {
      if (found) { dup = 1; exit 4 }
      p = 1; found = 1
    } else {
      p = 0
    }
    next
  }
  p { lines[++n] = $0 }
  END {
    if (dup) exit 4
    if (!found) exit 2
    end = n
    seen_ref = 0
    k = end
    while (k >= 1) {
      if (lines[k] ~ /^[ \t]*$/) {
        k--
      } else if (lines[k] ~ /^\[(Unreleased|v?[0-9][^]]*)\]:[ \t]/) {
        seen_ref = 1
        k--
      } else {
        break
      }
    }
    if (seen_ref) end = k
    nonempty = 0
    for (i = 1; i <= end; i++) {
      if (lines[i] ~ /[^ \t\r]/) nonempty = 1
    }
    if (!nonempty) exit 3
    for (i = 1; i <= end; i++) print lines[i]
  }
' CHANGELOG.md > "$stage/release-notes.md" || rc=$?
if [ "$rc" -eq 2 ]; then echo "CHANGELOG.md has no [$v] section" >&2; exit 1; fi
if [ "$rc" -eq 3 ]; then echo "CHANGELOG.md [$v] section is empty" >&2; exit 1; fi
if [ "$rc" -eq 4 ]; then echo "CHANGELOG.md has duplicate [$v] sections" >&2; exit 1; fi
if [ "$rc" -ne 0 ]; then exit "$rc"; fi
if [ -e .git ]; then
  commit=$(git rev-parse --short=7 HEAD 2>/dev/null || echo unknown)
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
mkdir "$stage/.prev"
for f in qstats.q.sha256 release-notes.md qstats.q; do
  if [ -e "dist/$f" ]; then
    mv "dist/$f" "$stage/.prev/$f"
  else
    : > "$stage/.prev/$f.absent"
  fi
done
mv "$stage/qstats.q" dist/qstats.q
mv "$stage/release-notes.md" dist/release-notes.md
mv "$stage/qstats.q.sha256" dist/qstats.q.sha256
published=1
rm -rf "$stage"
stage=
echo "built dist/qstats.q ($(wc -l < dist/qstats.q | tr -d ' ') lines)"
