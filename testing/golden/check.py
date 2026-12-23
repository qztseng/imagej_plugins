#!/usr/bin/env python3
"""check.py REFERENCE_DIR RECORDED_DIR [group ...] : does a recording of version 2 agree with version 1? Exit 1 if not.

Limits (reasons in v2/CHANGELOG.md):
  focus, fttc, cross-correlation PIV, all inputs   identical (text: numbers within 1e-9)
  adapt     at most 1 pixel in 10000 differs
  align     shifts within 0.001 pixel, aligned stacks within 1 grey level
  piv       displacements within 0.01 pixel for the NCC methods
  match     within 5e-5, un-normalised methods relative to |template sum| x image maximum;
            method 5 on the low-contrast images is not compared: OpenCV is wrong there (checked in GoldenTest)
"""
import array, os, sys, zipfile
A, B = sys.argv[1:3]; groups = sys.argv[3:] or "match adapt align piv piv_options fttc focus".split()
bad = []; count = 0; worst = {}

def arr(z, n):
    a = array.array({"u8": "B", "u16": "H", "f32": "f"}[n.rsplit(".", 1)[1]]); a.frombytes(z.read(n)); return a

def table(z, n):
    out = []
    for l in z.read(n).decode().splitlines():
        r = []
        for t in l.split():
            try: r.append(float(t))
            except ValueError: r.append(t)
        if r: out.append(r)
    return out

def text_diff(p, q, cols=None):
    if len(p) != len(q) or [len(r) for r in p] != [len(r) for r in q]: return float("inf")
    d = 0
    for r, s in zip(p, q):
        for c in range(len(r)) if cols is None else cols:
            if isinstance(r[c], str) or isinstance(s[c], str): d = d if r[c] == s[c] else float("inf")
            elif r[c] == r[c] or s[c] == s[c]: d = max(d, abs(r[c] - s[c]))
    return d

for g in groups:
    a, b = (zipfile.ZipFile(os.path.join(d, g + ".zip")) for d in (A, B))
    if sorted(a.namelist()) != sorted(b.namelist()): bad.append(g + ": different list of outputs")
    for n in a.namelist():
        if n not in b.namelist(): continue
        count += 1; limit = 0; kind = g
        if n.endswith(".txt"):
            cols = None; limit = 1e-9
            if g == "align" and n.endswith("shifts.txt"): limit = 1e-3
            if g.startswith("piv") and "xcorr" not in n: limit = 1e-2; cols = (2, 3); kind += " ncc"
            d = text_diff(table(a, n), table(b, n), cols)
        else:
            x, y = arr(a, n), arr(b, n)
            if len(x) != len(y): bad.append(n + ": size"); continue
            if g == "adapt": d = sum(p != q for p, q in zip(x, y)) / len(x); limit = 1e-4
            elif g == "match" and "/method" in n:
                if n.startswith("low_contrast") and "/method5" in n: continue
                scale = 1; limit = 5e-5; kind += " normalised"
                if n.split("/method")[1][0] in "024":
                    kind = "match other"; base = n.split("/method")[0]
                    names = [m for m in a.namelist() if m.startswith(base + "/image.") or m.startswith(base + "/template.")]
                    im, tp = sorted(names); u = 1 / 65535 if im.endswith("u16") else 1
                    scale = max(map(abs, arr(a, im))) * sum(map(abs, arr(a, tp))) * u * u
                d = max(abs(p - q) for p, q in zip(x, y)) / scale
            else:
                d = max(abs(p - q) for p, q in zip(x, y)); limit = 1 if g == "align" and "aligned" in n else 0
        worst[kind] = max(worst.get(kind, 0), d)
        if d > limit: bad.append("%s/%s: %.3g, limit %.3g" % (g, n, d, limit))
for k, v in worst.items(): print("%-18s worst %.3g" % (k, v))
print("%d outputs compared, %d outside the limits" % (count, len(bad)))
for l in bad[:40]: print("  " + l)
sys.exit(1 if bad else 0)
