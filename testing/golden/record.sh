#!/usr/bin/env bash
# record.sh <ij.jar> <out dir> : record golden outputs in plain ImageJ with the committed, unmodified binaries,
# or with the jars named in PLUGIN_JARS (absolute paths) and nothing else.
# Needs Java 8 (JAVA_HOME) and, on Linux, Xvfb. fttc needs piv.zip, so it runs last.
set -e
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd); ij=$(cd "$(dirname "$1")" && pwd)/$(basename "$1"); mkdir -p "$2"; out=$(cd "$2" && pwd)
W=${WORK:-$here/work}; rm -rf "$W"; mkdir -p "$W/app/plugins/jars" "$W/c" "$W/samples"
if [ -n "$PLUGIN_JARS" ]; then cp $PLUGIN_JARS "$W/app/plugins/"
else cp "$repo"/current/*.jar "$repo"/current/*.class "$W/app/plugins/"; cp "$repo"/current/libs_*/*.jar "$W/app/plugins/jars/"; fi
(cd "$W/samples" && "${JAVA_HOME:+$JAVA_HOME/bin/}jar" xf "$repo/samples/Template_Matching_sample.zip"); cp "$repo/samples/PIV test image stack.tif" "$W/samples/"
# ImageJ takes the current folder as its plugins folder if the name ends in "plugins", as this repo's does
cd "$W/app"
J="${JAVA_HOME:+$JAVA_HOME/bin/}"; p=:; n() { echo "$1"; }
command -v cygpath >/dev/null && { p=';'; n() { cygpath -m "$1"; }; }
"${J}javac" -nowarn -d "$(n "$W/c")" -cp "$(n "$ij")" "$(n "$here/Phase0_Golden.java")"
run() { mkdir -p "$W/home-$1"; X=; [ "$(uname -s)" = Linux ] && X="xvfb-run -n $2"
  $X "${JRUN:-${J}java}" -Xmx2g -Duser.home="$(n "$W/home-$1")" -Dplugins.dir="$(n "$W/app")" -Dorg.bytedeco.javacpp.cachedir="$(n "$W/cache-$1")" -cp "$(n "$W/c")$p$(n "$ij")" Phase0_Golden "$1" "$(n "$W/samples")" "$(n "$out")" >"$W/$1.log" 2>&1 || { echo "FAILED $1"; tail -20 "$W/$1.log"; return 1; }; grep GOLDEN "$W/$1.log"; }
fail=0; pids=; for g in ${GROUPS_ONLY:-match adapt align piv piv_options focus}; do i=$((${i:-120}+1)); run $g $i & pids="$pids $!"; done
for q in $pids; do wait $q || fail=1; done
[ -f "$out/piv.zip" ] && { run fttc 140 || fail=1; }
exit $fail
