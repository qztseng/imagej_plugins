# Changelog

## 2.0.0 (in development)

### Changed
- Template matching and adaptive threshold are now pure Java. OpenCV, JavaCV and JavaCPP are no longer needed.

### Numerical differences from version 1
- **Normalised correlation (method 5) on low-contrast, bright 8-bit and 32-bit images.** Version 1 used OpenCV, whose
  single-precision FFT loses accuracy there. On the test images its scores were wrong by up to 0.05 (8-bit) and
  1.1 (32-bit). Version 2 agrees with exact arithmetic to about 1e-8, so scores, and possibly match positions,
  can differ on such images.
- All other recorded matching results agree within 5e-5 (relative to the size of the terms for methods 0, 2 and 4).
- Adaptive threshold: 111 of 112 recorded results are identical; in the other one, one pixel differs.

### Kept from version 1
- A window whose contrast is tiny compared with its brightness counts as flat and scores 0 in method 5. In
  16-bit images this can affect real, faint structures.
