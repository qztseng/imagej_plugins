#!/usr/bin/env bash
# scenario.sh <label> <pristine Fiji dir> <test> <install steps...>
# Copies a pristine Fiji, applies the install steps, runs the probe, prints the report.
# Steps: site:NAME (live update site, read only)   loose:FILE   jar:FILE   core-javacpp:VERSION
# Always exits 0: these are reproductions, the report is the result.
label=$1; src=$2; test=$3; shift 3
here=$(cd "$(dirname "$0")/.." && pwd); repo=$(cd "$here/../.." && pwd)
work=${WORK:-$PWD/work}; mkdir -p "$work/$label" "$work/reports"; rm -rf "$work/$label"; cp -R "$src" "$work/$label"
F="$work/$label"; R="$work/reports/$label.txt"; O="$work/reports/$label.out"; : > "$O"
# macOS has no timeout; on Windows perl's alarm cannot stop a native program
lim() { if command -v timeout >/dev/null; then timeout -k 5 "$@"; else perl -e 'alarm shift; exec @ARGV' "$@"; fi; }
for s in "$@"; do v=${s#*:}; case $s in
  site:*) lim 90 "$F/fiji" --headless --update add-update-site "$v" "https://sites.imagej.net/$v/" >>"$O" 2>&1; sites=1;;
  loose:*) cp "$repo/$v" "$F/plugins/";;
  jar:*) cp "$repo/$v" "$F/jars/";;
  core-javacpp:*) jc=$v;;  # applied after the update, which would undo it
esac; done
[ -n "$sites" ] && { lim 150 "$F/fiji" --headless --update update >>"$O" 2>&1 || echo "updater exit $?" >>"$O"; }
[ -n "$jc" ] && { rm -f "$F"/jars/javacpp*.jar; curl -sf -o "$F/jars/javacpp-$jc.jar" "https://repo1.maven.org/maven2/org/bytedeco/javacpp/$jc/javacpp-$jc.jar"; }
cp "$here/build/Phase0_Probe.jar" "$F/plugins/"
{ echo "steps: $*"; echo "library jars:"; (cd "$F" && find jars plugins \( -name '*javacpp*' -o -name '*opencv*' -o -name 'javacv*' \) | sort | sed 's/^/  /'); } > "$R.head"
out=$R; mac="$here/probe/probe.ijm"
command -v cygpath >/dev/null && { out=$(cygpath -m "$R"); mac=$(cygpath -m "$mac"); }
cache="$work/$label/javacpp-cache"; command -v cygpath >/dev/null && cache=$(cygpath -m "$cache")
export JAVA_TOOL_OPTIONS="-Dorg.bytedeco.javacpp.cachedir=$cache"
# ImageJ takes the current folder as its plugins folder if the name ends in "plugins", as this repo's does
cd "$F" || exit 0
X=; [ "$(uname -s)" = Linux ] && X="xvfb-run -a"
# No report after 70 s: ask the JVM for a thread dump (macOS and Linux) so the log shows where it hangs
( sleep 70; [ -s "$R" ] || pkill -QUIT -f "$F/.*fiji-(linux|macos)-" ) >/dev/null 2>&1 &
lim 100 $X "$F/fiji" -macro "$mac" "$test|$out" >>"$O" 2>&1; rc=$?
[ -s "$R" ] || case $(uname -s) in MINGW*|MSYS*)   # the Windows launcher prints nothing: ask Java itself
  for j in "$F"/java/*/*/bin/java.exe; do [ -d "$F/jars/win64" ] && "$j" --module-path "$(cygpath -m "$F/jars/win64")" --list-modules 2>&1 | grep -v '^java\.\|^jdk\.' | head -5 >>"$O"; done;;
esac
{ echo "######## $label (launcher exit $rc)"; cat "$R.head"; if [ -s "$R" ]; then cat "$R"; else echo "FIJI DID NOT START / NO REPORT. Output:"; grep -v '^\.*$' "$O" | grep -vE 'Downloading| done$' | tail -${TAIL:-400}; fi; } > "$R.tmp"
mv "$R.tmp" "$R"; rm -f "$R.head"; cat "$R"; [ -n "$KEEP" ] || rm -rf "$F"; exit 0
