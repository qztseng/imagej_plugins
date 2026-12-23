#!/usr/bin/env bash
# record-in-fiji.sh <pristine Fiji dir> <out dir> : record golden outputs inside a real Fiji.
# PLUGIN_JARS: the plugin jars to install (absolute paths). RECORDER: jar with Phase0_Golden (built if unset, needs JAVA_HOME).
# PIV_INPUT: folder with the piv.zip that FTTC should read. GROUPS_ONLY, WORK as in record.sh. Each group gets a fresh copy of Fiji. Runs three at a time.
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd); src=$(cd "$1" && pwd); mkdir -p "$2"; out=$(cd "$2" && pwd)
W=${WORK:-$here/work-fiji}; mkdir -p "$W/samples" "$W/c"
J="${JAVA_HOME:+$JAVA_HOME/bin/}"; n() { if command -v cygpath >/dev/null; then cygpath -m "$1"; else echo "$1"; fi; }
(cd "$W/samples" && "${J}jar" xf "$(n "$repo/samples/Template_Matching_sample.zip")"); cp "$repo/samples/PIV test image stack.tif" "$W/samples/"
if [ -z "$RECORDER" ]; then
  ij=$(ls "$src"/jars/ij-1.*.jar | head -1)
  "${J}javac" -nowarn -source 8 -target 8 -d "$(n "$W/c")" -cp "$(n "$ij")" "$(n "$here/Phase0_Golden.java")" 2>/dev/null
  echo 'Plugins, "Phase0 Golden", Phase0_Golden' > "$W/c/plugins.config"; RECORDER=$W/Phase0_Golden.jar; "${J}jar" cf "$(n "$RECORDER")" -C "$(n "$W/c")" .
fi
echo 'a = split(getArgument(), "|"); run("Phase0 Golden", "group="+a[0]+" samples=["+a[1]+"] out=["+a[2]+"]");' > "$W/golden.ijm"
lim() { if command -v timeout >/dev/null; then timeout -k 5 "$@"; else perl -e 'alarm shift; exec @ARGV' "$@"; fi; }
run() { F="$W/fiji-$1"; rm -rf "$F"; cp -R "$src" "$F"; cp $PLUGIN_JARS "$RECORDER" "$F/plugins/"; rm -f "$out/$1.status"; X=; [ "$(uname -s)" = Linux ] && X="xvfb-run -a"
  # ImageJ finds a running copy through a file in the temp folder and would hand it this macro (always on Macs, default on Windows)
  t="$W/tmp-$1"; mkdir -p "$t"; [ -n "$SHARED_TMP" ] || export JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$(n "$t")"
  # not from a folder whose name ends in "plugins": ImageJ would take it as its plugins folder
  (cd "$F" && lim 240 $X "$F/fiji" -macro "$(n "$W/golden.ijm")" "$1|$(n "$W/samples")|$(n "$out")" > "$W/$1.log" 2>&1)
  if grep "GOLDEN OK" "$out/$1.status"; then rm -rf "$F"; else echo "FAILED $1"; cat "$out/$1.status"; tail -30 "$W/$1.log"; return 1; fi; }
fail=0
while read -r batch; do
  pids=; for g in $batch; do run $g & pids="$pids $!"; sleep 1; done
  for q in $pids; do wait $q || fail=1; done
done <<<"${GROUPS_ONLY:-$'piv match piv_options\nadapt align focus'}"
# FTTC reads PIV results: those just recorded, or those in the folder PIV_INPUT
if [ -n "$PIV_INPUT" ] || [ -f "$out/piv.zip" ]; then
  keep=$out; [ -n "$PIV_INPUT" ] && { out=$W/fttc-out; mkdir -p "$out"; cp "$PIV_INPUT"/piv.* "$out/"; }
  run fttc || fail=1; [ "$out" = "$keep" ] || cp "$out"/fttc.* "$keep/"
fi
exit $fail
