#!/usr/bin/env bash
# run-in-fiji.sh <pristine Fiji dir> <SaveAsMovie_.jar> <out dir> : movie round trips in a fresh copy of Fiji. Exit 0 if all are correct.
here=$(cd "$(dirname "$0")" && pwd); src=$(cd "$1" && pwd); jar=$(cd "$(dirname "$2")" && pwd)/$(basename "$2"); mkdir -p "$3"; out=$(cd "$3" && pwd)
W=${WORK:-$here/work}; mkdir -p "$W/c"; J="${JAVA_HOME:+$JAVA_HOME/bin/}"; n() { if command -v cygpath >/dev/null; then cygpath -m "$1"; else echo "$1"; fi; }
"${J}javac" -nowarn -source 8 -target 8 -d "$(n "$W/c")" -cp "$(n "$(ls "$src"/jars/ij-1.*.jar | head -1)")" "$(n "$here/Movie_Test.java")" 2>/dev/null
echo 'Plugins, "Movie Test", Movie_Test' > "$W/c/plugins.config"; "${J}jar" cf "$(n "$W/Movie_Test.jar")" -C "$(n "$W/c")" .
echo 'run("Movie Test", "out=["+getArgument()+"]");' > "$W/movie.ijm"
rm -rf "$W/fiji"; cp -R "$src" "$W/fiji"; cp "$jar" "$W/Movie_Test.jar" "$W/fiji/plugins/"; rm -f "$out/movie.txt"; cp "$here/movie_with_sound" "$out/"
lim() { if command -v timeout >/dev/null; then timeout -k 5 "$@"; else perl -e 'alarm shift; exec @ARGV' "$@"; fi; }
X=; [ "$(uname -s)" = Linux ] && X="xvfb-run -a"
(cd "$W/fiji" && lim 180 $X ./fiji -macro "$(n "$W/movie.ijm")" "$(n "$out")" > "$out/fiji.log" 2>&1)
cat "$out/movie.txt" 2>/dev/null || { echo "Fiji wrote no report"; tail -30 "$out/fiji.log"; }
grep -qE '^MOVIE ([0-9]+) of \1 correct' "$out/movie.txt"
