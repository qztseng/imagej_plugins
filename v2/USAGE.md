# User guide

Every command can be recorded with Plugins > Macros > Record... The macros below use the folder `/data/`; on Windows
write paths with `/` too, for example `C:/data/`. Tutorials with pictures are on the
[website](https://sites.google.com/site/qingzongtseng/imagejplugins).

All plugins calculate with the stored pixel values. Changing Brightness/Contrast does not change a result, unless you
click Apply there, which changes the pixels.

- [PIV](#piv)
- [FTTC (traction force)](#fttc)
- [Template Matching](#template-matching)
- [Align slices](#align-slices)
- [Adaptive threshold](#adaptive-threshold)
- [Find focused slices](#find-focused-slices)
- [Movies](#movies)

## PIV
Plugins > PIV. Measures the displacement between the two slices of a stack; a stack with more slices has to be split into
pairs (see the last example). For traction force microscopy, slice 1 is the relaxed image and slice 2 the stressed one.

| Command | Use |
|---|---|
| iterative PIV(Cross-correlation)... | only window sizes; they must be powers of 2 |
| iterative PIV(Basic)... | also search windows and a correlation threshold; vector spacing is half the window |
| iterative PIV(Advanced)... | everything, and batch mode |
| iterative PIV(Debug)... | as Advanced, with details in the log |
| plot... | draws a saved result |
| Post-process saved PIV... | filters one saved result or a whole folder |

- **Interrogation window** (`piv1`, `piv2`, `piv3`): one size for each pass, from large to small. 0 skips the pass. A
  quarter of the image is a good first size.
- **Search window** (`sw1`...): larger than the interrogation window, for example window + 2 x the largest expected
  displacement. This uses normalized correlation and is the more robust choice. Equal sizes mean plain
  cross-correlation.
- **Vector spacing** (`vs1`...): distance between vectors, only in Advanced.
- **Correlation threshold** (`correlation`): vectors with a lower score are replaced by the median of their neighbours. It
  has no effect with plain cross-correlation.

In macros, give every size. One that is left out keeps the value last used in this session.

Post-processing after the last pass is described in the [README](README.md#piv-post-processing).

```
open("/data/pair.tif");
run("iterative PIV(Basic)...", "piv1=128 sw1=256 piv2=64 sw2=128 piv3=0 sw3=0 correlation=0.6 normalized_median_test noise=0.2 threshold=5 save=[/data/pair.txt]");
```
Batch mode saves the result and plot of every pass in a folder, without any dialog:
```
open("/data/pair.tif");
run("iterative PIV(Advanced)...", "piv1=128 sw1=256 vs1=64 piv2=64 sw2=128 vs2=32 piv3=0 sw3=0 vs3=0 correlation=0.6 batch normalized_median_test noise=0.2 threshold=5 path=[/data/]");
```
A movie with more than two slices, each slice compared with the one before:
```
open("/data/series.tif"); rename("series"); n = nSlices;
for (i = 1; i < n; i++) {
	selectWindow("series"); run("Duplicate...", "title=pair" + i + " duplicate range=" + i + "-" + (i + 1));
	run("iterative PIV(Cross-correlation)...", "piv1=128 piv2=64 piv3=0 save=[/data/series_" + i + ".txt]");
	selectWindow("series"); close("\\Others");
}
```

### Result file
One line for each vector, columns separated by spaces, no header:

| Column | Meaning |
|---|---|
| 1, 2 | x, y: centre of the window, in pixels |
| 3, 4, 5 | dx, dy and length of the displacement, in pixels; positive is right and down |
| 6 | angle to the vector of the previous pass |
| 7 | correlation value |
| 8-12 | the same five values for the second-best peak |
| 13, 14, 15 | dx, dy and length from the previous pass |
| 16 | 0: measured; 999 or 9999: replaced by the neighbours' median; 21: second peak used; -1: invalid |

## FTTC
Plugins > FTTC > FTTC. Calculates traction forces from a PIV result file (Fourier transform traction cytometry). Give the
pixel size in micron, the Poisson ratio and Young's modulus (Pascal) of the gel, and the regularization factor. Then
choose the file. The result `Traction_<name>` is written next to it with the columns x, y (pixels), traction x, traction y
and magnitude (Pascal). Plugins > FTTC > plot FTTC draws such a file.
```
run("FTTC ", "pixel=0.1 poisson=0.5 young's=5000 regularization=0.000000001 plot plot=1000 plot_0=1000 select=[/data/pair.txt]");
```
Note the space in `"FTTC "`; the commands are named as in version 1.

## Template Matching
Plugins > Template Matching > cvMatch_Template... Finds where a small image (the template) fits best in a larger one. Both
must be open. Of the six methods, *Normalized correlation coefficient* is the usual choice: 1 is a perfect match.

- `output`: position of the match in the Results table; `log`: in the log
- `show`: image of the scores
- `multiple`: all matches above `threshold`, separated by at least `tolerence` (spelled like this) as in Find Maxima
```
run("cvMatch_Template...", "image=big method=[Normalized correlation coefficient] template=tpl output tolerence=0.1 threshold=0.8");
```

## Align slices
Plugins > Template Matching > Align slices in stack... Draw a rectangle around a landmark in the slice that the others
should follow. The landmark is searched in every slice, and the slices are moved in place. A search area other than 0
limits the search to that many pixels around the rectangle. The Results table lists the shifts.
```
run("Align slices in stack...", "method=5 windowsizex=70 windowsizey=60 x0=60 y0=65 swindow=20 subpixel=true itpmethod=0 ref.slice=1 show=true");
```
`method` is 0 to 5 in the order of the dialog, `x0`, `y0`, `windowsizex` and `windowsizey` are the rectangle, `itpmethod` is
0 for bilinear and 1 for bicubic. Methods 0 and 1 (square difference) gave wrong shifts in version 1.

## Adaptive threshold
Plugins > adaptiveThr. For 8-bit grey images. Each pixel is compared with the mean (or weighted mean) of the block around
it, minus a constant. Choose a block about as large as the features. In a stack, the plugin asks whether to process all
slices; in a macro, `stack` does that. `output` makes a new mask and leaves the image unchanged.
```
run("adaptiveThr ", "using=[Weighted mean] from=15 then=-5 output stack");
```
Note the space in `"adaptiveThr "`.

## Find focused slices
Plugins > Find focused slices. Uses the normalized variance (Groen 1985) as focus score and makes a new stack of the
slices that reach a percentage of the best score. The original slice number is in the slice label. With a selection, only
the pixels inside it count. Stacks with one channel and one time point only.

- `select`: percentage of the best score; `variance`: lowest score accepted
- `edge`: score after an edge filter; `select_only`: only slices next to each other
- `verbose`: scores in the log; `log`: selected slices as a table named Find_Focus; `table_only`: no image
```
run("Find focused slices", "select=80 variance=0 select_only log");
```

## Movies
File > Save As > Movie... and File > Import > Movie(ffmpeg)... Both need Fiji, which contains FFmpeg. In plain ImageJ use
its own File > Save As > AVI... instead.

| Codec | File |
|---|---|
| MPEG4 | .avi, .mov or .mp4 |
| H.264 | always .mov |
| WMV7 | .avi, or .wmv if .mov or .mp4 is chosen |
| FLV | always .flv |
| RAW (uncompressed) | always .avi |

Overlays and channel colours are drawn into the movie. Width and height should be even numbers. *Use less memory* is slower
and meant for large virtual stacks.
```
run("Movie...", "frame=10 container=.mov using=H.264 video=high save=[/data/movie.mov]");
run("Movie(ffmpeg)...", "import=[/data/movie.mov] starting=1 endnig=20 convert");
```
`endnig` is spelled like that in the dialog, and is kept so that old macros work. `convert` makes 8-bit grey images.
For a chosen bit rate use `video=custom custom=2000` (kb/s).

The import loads all chosen frames into memory. For very large movies, or to write H.265, see the separate plugin
[FFmpeg Video Import/Export](https://imagej.net/plugins/ffmpeg-video-import-export), which can open a movie as a virtual
stack. It does not draw overlays into the movie (version 0.6.4), and its installer replaces Fiji's FFmpeg file.

## Problems?
- **"NoClassDefFoundError", "UnsatisfiedLinkError" or "NoSuchMethodError":** files of version 1 are probably still
  installed. Follow step 1 of [Install](README.md#install).
- **A command appears twice, or the old dialog opens:** an old jar or `.class` file is still in the `plugins` folder.
- Otherwise [open an issue](https://github.com/qztseng/imagej_plugins/issues) with the text of the error, the version from
  Help > About ImageJ..., and your system.
