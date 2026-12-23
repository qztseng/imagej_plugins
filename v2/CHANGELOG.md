# Changelog

## 2.0.0

### Changed
- Template matching and adaptive threshold are now pure Java. OpenCV, JavaCV and JavaCPP are no longer needed.
- Movie import and export uses the FFmpeg library that comes with Fiji, so it no longer replaces Fiji's own files. In
  plain ImageJ, which has no FFmpeg, it now says so. All five codecs and three containers are kept. The newer
  FFmpeg compresses slightly differently, so file sizes differ, mostly for H.264.
- The menu entry `Import Movie(ffmpeg` got its missing closing bracket. `File > Import > Movie(ffmpeg)...` is unchanged.

### New options
- Adaptive threshold processes the whole stack when you answer Yes to the question about it, or with `stack` in a
  macro. Version 1 asked, but only did the current slice.
- Find focused slices: `table_only` gives the results table without an image.

### PIV post-processing
- One dialog with all settings replaces the "What to do?" menu that had to be applied, accepted or restored step by
  step. The vector plot shows the result while you change a value, marks the replaced vectors and counts them. The
  result is always calculated from the original vectors, so there is nothing to restore.
- Both tests can be used together and repeated.
- It works from macros and records as one command, for every PIV command: add for example
  `normalized_median_test noise=0.2 threshold=5 save=[/path/result.txt]`. Without `save=` nothing is written and no
  file dialog opens. Macros of version 1 with `what=[...]` still work; they used to repeat forever.
- New command `Plugins > PIV > Post-process saved PIV...` for one saved PIV file or a whole folder.
- In batch mode of the Advanced command the same keys work next to `postprocessing=NMT` and `postprocessing=DMT`.

### Numerical differences from version 1
These come from the new calculation code. Intended corrections follow in the next section.
- **Normalised correlation (method 5) on low-contrast, bright 8-bit and 32-bit images.** Version 1 used OpenCV, whose
  single-precision FFT loses accuracy there. On the test images its scores were wrong by up to 0.05 (8-bit) and
  1.1 (32-bit). Version 2 agrees with exact arithmetic to about 1e-8, so scores, and possibly match positions,
  can differ on such images.
- All other recorded matching results agree within 5e-5 (relative to the size of the terms for methods 0, 2 and 4).
- Adaptive threshold: 111 of 112 recorded results are identical; in the other one, one pixel differs.
- PIV with the template-matching methods: displacements agree within 0.005 pixel (0.0003 pixel on the 8-bit test
  images). The position listed for the second-best peak can differ more. Cross-correlation PIV is identical.
- Align slices: shifts agree within 0.0002 pixel; interpolated 8/16-bit stacks within 1 grey level.
- FTTC and Find focused slices: identical.

### Corrections that change results
- **PIV, dynamic mean test:** it used the variance where the dialog and the literature say standard deviation. The
  limit is now C1 + C2 x standard deviation, so other vectors can be rejected than before.
- **PIV, batch mode:** macros with `postprocessing=None` or `postprocessing=NMT` ran the dynamic mean test instead.
  The chosen method is now used.
- **Find focused slices:** the selected slices are now in their original order. Slices before the best one used to end up
  at the end, in version 1 for example 4 5 6 1 2 3.
- **Find focused slices, 32-bit and colour images:** the variance was calculated from the wrong numbers. With a ROI, only
  the pixels inside it count now. 8-bit and 16-bit values without a ROI are unchanged. A stack without any contrast
  gives a message instead of an error.
- **Align slices, square-difference methods (0 and 1):** these took the worst match instead of the best one. On the
  test stack the shifts were wrong by up to 73 pixels; now they agree with method 5 within 0.6 pixel.
- **Align slices, interpolation:** "Bilinear" moved by whole pixels only and "Bicubic" was bilinear. Both now do what
  they say, so sub-pixel aligned stacks change. The shifts in the table change by less than 0.001 pixel.
- Align slices also stops on Cancel, works with `show=false`, and accepts `sWindow`, `subPixel` and `itpMethod` in
  macros in any of the documented spellings.
- **Template Matching:** the best match is right even if all scores are negative. Colour images, a template larger than
  the image, and multiple matching without a result give a message instead of an error.
- **8-bit images with changed Brightness/Contrast:** Template Matching, Align slices, PIV with the template-matching
  methods and adaptive threshold used the displayed grey values. They now always use the stored pixel values, as they
  already did for 16-bit and 32-bit images. To work on the adjusted values, click Apply in the Brightness/Contrast
  window first, which changes the pixels. Images whose contrast was not changed give the same results as before.
- **FTTC on grids with an even number of columns or rows:** the correction for the highest frequency was applied one
  position too far. On the test data the tractions change by 0.06 to 0.4% (rms) with regularisation and by 5% without.
  Grids with odd numbers are unchanged.
- **FTTC and PIV files on computers with a decimal comma:** files are always written with a decimal point and without
  separators for thousands, and read correctly in both notations. The plugins stop if a file cannot be read.
- **PIV with mixed settings:** each pass uses cross-correlation if its two window sizes are equal, and template matching
  otherwise. Before, the first pass decided for all, and the other passes could return zeros. A search window larger
  than the image gives a message.
- **PIV, cross-correlation, near the image border:** where the window could not move as far as the previous pass asked,
  the difference was added to the result. In a test with a shift of 40 pixels, border vectors were wrong by 24.
- **PIV, windows without a correlation peak:** they got the displacement of the previous window. Now they are 0 and
  flagged as invalid, so the median of the neighbours replaces them, also after the first pass.
- **PIV, sub-pixel fit:** next to a correlation value of exactly 0, the vertical fit used horizontal values.
- PIV no longer clears the Results table.
- **Movie import:** frames of the sound track were counted as pictures, so movies with sound came in incomplete, and the
  wrong range was imported. File names without an extension work, Cancel cancels, and unreadable frames are logged.
- **Saving a movie with reduced memory use:** some frames could show the slice before, because the plugin stepped through
  the image window, which updates in the background. It no longer uses the window.

### Kept from version 1
- A window whose contrast is tiny compared with its brightness counts as flat and scores 0 in method 5. In
  16-bit images this can affect real, faint structures.

### Packaging
- Each plugin is one jar in `plugins/`. Remove version 1's files first, see [Install](README.md#install). Menu commands and
  macro options of version 1 still work.
- Each jar contains its version number, the license and, where it applies, a notice about the libraries inside.
- FTTC: the source now contains the decimal-point fix that version 1's jar already had.
- `PIV.cvMatchTemplate` and `TemplateMatching.cvMatch_Template.doMatch` remain available to scripts.
