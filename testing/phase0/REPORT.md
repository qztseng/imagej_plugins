# Phase 0 report: evidence before changes

Date: 2026-12-23. Plugins tested: the unmodified binaries in `current/`. Nothing was uploaded to any
update site; the live sites were only read, from throwaway Fiji copies.
Fiji versions: `latest` of 2026-12-15 (ImageJ 2.18.0/1.54p, Java 21.0.13.1) and `stable` of 2026-11-12
(ImageJ 2.16.0/1.54p, Java 8u452).

## Most urgent: the update sites stop current Fiji from starting

On current Fiji (Java 21) for **Linux x64 and Windows x64**, enabling the update site and updating leaves a
Fiji that no longer starts:

    java.lang.module.FindException: Unable to derive module descriptor for .../jars/linux64/opencv-linux-x86_64.jar
    Caused by: java.lang.IllegalArgumentException: opencv.linux.x86.64: Invalid module name: '64' is not a Java identifier

Cause: Fiji's launcher puts `jars/linux64` and `jars/win64` on Java's module path. Java derives a module name
from each file name, and `opencv-linux-x86_64.jar` / `opencv-windows-x86_64.jar` give an illegal one.

| Checked on Linux, Java 21 | Result |
|---|---|
| Sites Template_Matching, adaptiveThreshold, iterativePIV | each one breaks start-up |
| Running the updater from the broken Fiji | fails the same way, so users **cannot repair it by updating** |
| Deleting `jars/linux64/opencv-linux-x86_64.jar` | Fiji starts again; the plugin then lacks its native library |
| Same jar renamed `opencv-4.0.1-1.4.4-linux-x86_64.jar` | Fiji starts and Align slices works |

Windows: same error, seen with Template_Matching and adaptiveThreshold; iterativePIV and the two remedies were
not tried there. macOS is not affected, because its jar sits in `jars/macosx`, which is not on the module path.

Consequence for Phase 3: marking the old jars obsolete does not reach people who are already broken. The
release notes and the web pages must tell them which file to delete.

## 1. Reproducing the reports

| Report | Result |
|---|---|
| R6 loose `.class` | **Reproduced** on Linux, Windows, Intel Mac and Apple Silicon with Java 21: `Plugin or class not found: "Find_focused_slices" (java.lang.ClassNotFoundException...)`. Works on Java 8. The same class packed in a jar works on Java 21 (tested on Linux). |
| R1, R2 Apple Silicon | **R1 reproduced** on a macos-15 arm64 runner, native Fiji, Java 21, using the live site: `UnsatisfiedLinkError: no jniopencv_core in java.library.path: .../lib/macos-arm64`. R2 is the same cause, but adaptive threshold stops earlier there, on the loose-class error. |
| R3 | **Loaded version identified** from the trace: Loader lines 941 and 1225 fit only JavaCPP 1.4.2, which the IJ-OpenCV site ships. The failure itself was **not reproduced**: the same mix works on Windows Server 2022. The report also says "Can't find dependent libraries", which points to Windows DLLs missing on that PC (unproven). |
| R7 | **Loaded version identified**: Loader lines 1282 and 1825 fit only JavaCPP 1.5.8, the version Fiji 2.14.0 (the one in the report) is built with. Alone it is harmless: with a complete hand-copied set, Align slices works on Windows with 1.5.8. The missing piece was therefore probably the native jar (unproven). |
| R4, R7, R8 "Could not initialize class" | **Message reproduced** (Java 8, Linux and Windows). It is only the second error: the first attempt fails with `no jniopencv_core`, every later attempt says `Could not initialize class`. Triggered by Fiji's own JavaCPP plus the plugin's `opencv.jar` without its native jar. |
| R5 | **Likely explained**: after moving to a Java 21 Fiji, adaptive threshold cannot load on macOS (loose class), and Fiji does not start on Windows and Linux. The report has no trace, so this is not proven. |

Mixed library versions alone were **not** enough to cause R3/R4/R7. With Java 8, on both Linux and Windows,
these all worked: JavaCPP 1.5.10 or 1.5.8 with OpenCV 4.0.1, and IJ-OpenCV's 1.4.2/3.4.2. A missing native
library was needed. The Windows machine was a GitHub runner, which has more system DLLs than a plain PC.

**Fiji `stable` on Apple Silicon does not necessarily run its bundled Java 8.** On the runner, its native launcher
used an installed arm64 Java 21, and all six scenarios failed. This may be why the author could not
reproduce R1 on an M4: without a native Java, Fiji may run as Intel, where the old libraries work. Intel mode on
Apple Silicon was **not tested**: GitHub had no free arm64 Mac for that job.

## 2. Committed binaries against committed source

Each source file was compiled with JDK 8 and compared with the committed binary, instruction by instruction.

| Binary | Result |
|---|---|
| PIV_.jar, Template_Matching.jar, SaveAsMovie_.jar, Find_focused_slices.class, adaptiveThr_.class | identical code |
| **FTTC_.jar** | **differs**: the jar is newer than the source |

The jar reads displacement files with `Locale.US` and digit grouping off; the committed `FTTC_.java` and
`plot_FTTC.java` use the computer's own locale. With only that change applied, both compile to the code in the jar. Users of the jar therefore do not have the comma-decimal bug
listed in the research notes, but a rebuild from the source would bring it in. The source must be corrected
first.

`javacpp.jar`, `javacv.jar`, `opencv.jar` and `opencv-linux-x86_64.jar` are byte-identical to Maven Central
(1.4.4 / 4.0.1-1.4.4).

## 3. Golden outputs

In `testing/golden/reference/`: 6 matching methods at 8/16/32 bit on textured, noisy, repetitive, flat,
low-contrast and real images; the window sizes PIV uses; 112 adaptive-threshold settings plus ROI, display
range and mask output; 74 Align slices runs; 10 PIV runs; 6 FTTC runs; Find focused slices. `record.sh`
records them, `compare.py` compares two recordings.

| Compared with the reference | Result |
|---|---|
| Second run, same machine | bit-identical |
| GitHub Linux and Intel Mac runners | bit-identical |
| GitHub Windows runner | bit-identical except one PIV file, by 1e-12 px |
| Inside real Fiji `stable`, Java 8 | bit-identical (the PIV options group was not run there) |

So OpenCV's platform differences do not explain any deviation: what the port changes is the port's doing.

Not covered: large images (speed, Phase 1), PIV with dialogs, the movie plugin, and Template Matching's
multi-match option.

### Known bugs, now confirmed in the real plugins and stored in the reference as they are
- Find focused slices: output order 4 5 6 1 2 3 when slice 4 is the sharpest.
- PIV batch mode: post-processing "None" and "NMT" give byte-identical files, both different from no
  post-processing. The choice is not honoured.
- Align slices: method 0 (square difference) picks the worst match.
- Adaptive threshold: the display range changes the result (9425 white pixels become 11061).

### Corrections to the research notes
- FTTC comma-decimal bug: in the source only, not in the jar users have.
- Adaptive threshold does respect a rectangular ROI: pixels outside it are left alone.

## 4. What this changes in the plan
1. Pure Java removes R1-R4, R7, R8 and the start-up failure together, because no native jar is shipped.
2. All plugins must be jars; a loose `.class` cannot work on current Fiji.
3. Correct the FTTC source before building from it.
4. The migration needs manual instructions for people whose Fiji no longer starts.

## Practical note
ImageJ takes the current folder as its plugins folder when the folder's name ends in "plugins". This
repository's name does, so starting ImageJ from the repository root also loads the `legacy/` jars.

## How to repeat
`testing/phase0/repro/scenario.sh` runs one scenario; `.github/workflows/phase0-repro.yml` runs all of them on
macOS, Windows and Linux; `.github/workflows/phase0-golden.yml` repeats the golden comparison.
