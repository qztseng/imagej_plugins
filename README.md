# ImageJ plugins by Qingzong TSENG

| Plugin | What it does |
|---|---|
| Template Matching | finds an object in an image; aligns the slices of a stack to a landmark |
| PIV | particle image velocimetry: displacement field between two images |
| FTTC | traction forces from a PIV displacement field |
| Adaptive threshold | local threshold with live preview |
| Find focused slices | picks the sharpest slices of a Z stack |
| Save as Movie | writes stacks as AVI, MOV, MP4, WMV or FLV, and reads movies |

**Version 2** works on current Fiji and on Fiji stable (Java 8), on Windows, Linux and Macs including Apple Silicon. All
plugins except Save as Movie also work in plain ImageJ. There are no OpenCV or JavaCV files to install any more.

- [Download](https://github.com/qztseng/imagej_plugins/releases/latest)
- [Installation and overview](v2/README.md)
- [User guide with macro examples](v2/USAGE.md)
- [What changed since version 1](v2/CHANGELOG.md). Some corrections change results.

Tutorials: https://sites.google.com/site/qingzongtseng/imagejplugins

## Folders
- `v2/`: version 2, source code
- `current/`: version 1, kept for existing links and to repeat old analyses
- `legacy/`: older files
- `samples/`, `macro_scripts/`: example images and macros
- `testing/`: automatic tests in real Fiji installations

License: [GPL-3.0](LICENSE)
