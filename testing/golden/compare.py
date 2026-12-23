#!/usr/bin/env python3
"""compare.py REFERENCE_DIR OTHER_DIR : numeric comparison of two golden recordings.

Prints one line per kind of output. Exit 1 only if files or entries are missing or shapes differ:
how much difference is acceptable is for the reader (or the port's tests) to decide.
"""
import array, collections, os, re, sys, zipfile
A, B = sys.argv[1:3]
bad = 0
rows = collections.OrderedDict()

def nums(b, ext):
    if ext == "txt":
        out = []
        for t in b.decode().replace("\n", " ").split():
            try: out.append(float(t))
            except ValueError: out.append(t)
        return out
    a = array.array({"u8": "B", "u16": "H", "f32": "f"}[ext]); a.frombytes(b); return a

for f in sorted(os.listdir(A)):
    if not f.endswith(".zip"): continue
    if not os.path.exists(os.path.join(B, f)):
        print("MISSING", f); bad = 1; continue
    za, zb = zipfile.ZipFile(os.path.join(A, f)), zipfile.ZipFile(os.path.join(B, f))
    names = set(zb.namelist())
    for n in za.namelist():
        base, ext = n.rsplit(".", 1)
        if n not in names: print("MISSING", f, n); bad = 1; continue
        x, y = za.read(n), zb.read(n)
        g = f[:-4]
        if g == "match":
            p = base.split("/"); key = (g, p[1], p[2])
        elif g == "align": key = (g, base.split("/")[-1], ext)
        elif g.startswith("piv"): key = (g, re.sub(r".*_(PIV\d)", r"\1", base), ext)
        elif g == "adapt": key = (g, "gaussian" if "gaussian" in base else "mean/other", ext)
        else: key = (g, base.split("/")[0], ext)
        r = rows.setdefault(key, dict(n=0, same=0, worst=0.0, where="", px=0, peak=0))
        r["n"] += 1
        if x == y: r["same"] += 1; continue
        a, b = nums(x, ext), nums(y, ext)
        if len(a) != len(b): print("SHAPE", f, n, len(a), len(b)); bad = 1; continue
        scale = max((abs(v) for v in a), default=1) or 1 if g == "match" else 1
        d = 0.0
        for u, v in zip(a, b):
            if u != v:
                r["px"] += 1
                d = max(d, abs(u - v) / scale if isinstance(u, (int, float)) and isinstance(v, (int, float)) else float("inf"))
        if d > r["worst"]: r["worst"], r["where"] = d, n
        if g == "match" and "method" in base:
            pick = min if base[-1] in "01" else max
            if a.index(pick(a)) != b.index(pick(b)): r["peak"] += 1; r.setdefault("peaks", []).append(base)
print("%-34s %6s %9s %11s %6s  %s" % ("output", "files", "identical", "worst diff", "peaks", "worst case (match: relative to map maximum)"))
for k, r in rows.items():
    print("%-34s %6d %9d %11.3g %6s  %s" % (" ".join(k), r["n"], r["same"], r["worst"], r["peak"] or "", r["where"]))
moved = [p for r in rows.values() for p in r.get("peaks", [])]
if moved: print("best-match pixel differs in:", ", ".join(moved))
sys.exit(bad)
