#!/usr/bin/env bash
# run-in-fiji.sh <pristine Fiji dir> <new work dir> <test> : runs test.ijm in a fresh copy of Fiji. PLUGIN_JARS: jars to
# install (absolute paths). PART: only this part of the test. Exit 0 if every check passed.
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd); mkdir -p "$2/out" "$2/tmp"; W=$(cd "$2" && pwd)
n() { if command -v cygpath >/dev/null; then cygpath -m "$1"; else echo "$1"; fi; }
cp -R "$src" "$W/F"; cp $PLUGIN_JARS "$W/F/plugins/"; cp "$here/../../samples/PIV test image stack.tif" "$W/s.tif"
export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$(n "$W/tmp")"; X=; [ "$(uname -s)" = Linux ] && X="xvfb-run -a"
lim() { if command -v timeout >/dev/null; then timeout -k 5 "$@"; else perl -e 'alarm shift; exec @ARGV' "$@"; fi; }
exe=$(ls "$W"/F/fiji "$W"/F/ImageJ-linux64 2>/dev/null | head -1)
# shortly before the time limit: what is Java waiting for? (jstack must come from the Java that Fiji runs on)
( sleep $((${LIMIT:-100} - 15)); js=$(find "$W/F" -name 'jstack' -o -name 'jstack.exe' | head -1); [ -n "$js" ] || exit
  for p in $("$(dirname "$js")/jps" -q 2>/dev/null); do "$js" "${p%$'\r'}" 2>/dev/null | grep -A28 -E '^"(AWT-EventQueue|main|Run\$|Macro|SciJava|Thread)|deadlock'; done > "$W/threads.txt" ) & dump=$!
(cd "$W/F" && lim ${LIMIT:-100} $X "$exe" -macro "$(n "$here/$3.ijm")" "$(n "$W/s.tif")|$(n "$W/out")/|$PART" > "$W/log" 2>&1)
kill $dump 2>/dev/null
cat "$W/out/result.txt"; grep -q "DONE, 0 failed" "$W/out/result.txt" || { tail -20 "$W/log"; head -300 "$W/threads.txt"; exit 1; }
