# Changelog

## 2.0.0 (in development)

### Changed
- Template matching and adaptive threshold are now pure Java. OpenCV, JavaCV and JavaCPP are no longer needed.
- Movie import and export uses the FFmpeg library that comes with Fiji, so it no longer replaces Fiji's own files. In
  plain ImageJ, which has no FFmpeg, it now says so. All five codecs and three containers are kept. The newer
  FFmpeg compresses slightly differently, so file sizes differ, mostly for H.264.
- The menu entry `Import Movie(ffmpeg` got its missing closing bracket. `File > Import > Movie(ffmpeg)...` is unchanged.

### Numerical differences from version 1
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

### Kept from version 1
- A window whose contrast is tiny compared with its brightness counts as flat and scores 0 in method 5. In
  16-bit images this can affect real, faint structures.

### Packaging
- Each plugin is one jar in `plugins/`. Remove version 1's files first, including `adaptiveThr_.class` and
  `Find_focused_slices.class`. Menu commands and macro options are unchanged.
- FTTC: the source now contains the decimal-point fix that version 1's jar already had.
- `PIV.cvMatchTemplate` and `TemplateMatching.cvMatch_Template.doMatch` remain available to scripts.
