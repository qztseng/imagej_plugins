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

What changed: [CHANGELOG.md](CHANGELOG.md).

## Build
`cd v2 && mvn package` with JDK 8 or later; the jars are in `*/target/`. The tests compare the results with those
recorded from version 1 in [`testing/golden`](../testing/golden).
