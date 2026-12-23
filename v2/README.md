# ImageJ plugins, version 2

Version 2 of the plugins in [`current/`](../current), for current Fiji (Java 21), Fiji stable (Java 8) and plain
ImageJ. **Not released yet.**

| Jar | Menu |
|---|---|
| `Template_Matching.jar` | Plugins > Template Matching |
| `PIV_.jar` | Plugins > PIV |
| `adaptiveThr_.jar` | Plugins > adaptiveThr |
| `FTTC_.jar` | Plugins > FTTC |
| `Find_focused_slices.jar` | Plugins > Find focused slices |
| `SaveAsMovie_.jar` | File > Save As > Movie..., File > Import > Movie(ffmpeg)... (needs Fiji) |

## Install
1. If you used version 1: disable its update sites (Help > Update... > Manage update sites), let the updater restore
   Fiji's own files, and delete `adaptiveThr_.class` and `Find_focused_slices.class` from the `plugins` folder.
2. Copy the jars you need into the `plugins` folder and restart. No other files are needed.

## PIV post-processing
After the last pass, a dialog offers two tests for wrong vectors. Tick one or both; the plot shows the result at once and
marks what was replaced. **Save result** writes the vectors, **Don't save** leaves them as measured.

In a macro, give the settings in the PIV command, or process saved files later:
```
run("iterative PIV(Cross-correlation)...", "piv1=128 piv2=64 piv3=32 normalized_median_test noise=0.2 threshold=5 save=[/data/result.txt]");
run("Post-process saved PIV...", "input=[/data/piv] output=[/data/filtered] dynamic_mean_test c1=3 c2=1 save_plots");
```
`input` is a file or a folder (then all files ending in `_disp.txt`, or in the text given with `files=`).
| Key | Default | Meaning |
|---|---|---|
| `normalized_median_test` | off | with `noise` (0.2 pixels) and `threshold` (5) |
| `dynamic_mean_test` | off | with `c1` (3 pixels) and `c2` (1 x standard deviation) |
| `repeat` | 1 | how often the chosen tests run |

In macros, give every window size, as the macro recorder does. A size that is left out keeps the value last used in
this ImageJ session, for example the search windows (`sw1`, `sw2`, `sw3`) of an earlier Advanced PIV.

What changed: [CHANGELOG.md](CHANGELOG.md).

## Build
`cd v2 && mvn package` with JDK 8 or later; the jars are in `*/target/`. The tests compare the results with those
recorded from version 1 in [`testing/golden`](../testing/golden).
