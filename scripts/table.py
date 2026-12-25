#!/usr/bin/env python3
"""Usage: table.py <outputs folder>. Writes the table of all test cases (stress as pv_virial in Ha)."""
import gzip, os, re, sys
O = sys.argv[1]
def read(build, slab, solver):
    f = f"{O}/{build}/{slab}_{solver}.out.gz"
    if not os.path.exists(f): return None
    t = gzip.open(f, "rt", errors="replace").read()
    def block(title):
        m = re.search(r"DEBUG\| " + title + r" pv_virial \[a\.u\.\]\n((?: DEBUG\|.*\n){3})", t)
        return [[float(x) for x in l.split()[1:]] for l in m.group(1).splitlines()] if m else None
    b = block("Numerical"), block("Analytical")
    if None in b: return "stops" if "[ABORT]" in t else None
    return b
def plane(slab): return [0, 2] if "vacuum_y" in slab else [1, 2] if "vacuum_x" in slab else [0, 1]
def error(r, slab):
    if r is None or r == "stops": return r or "not run"
    p = plane(slab); return max(abs(r[0][i][j] - r[1][i][j]) for i in p for j in p)
show = lambda e: e if isinstance(e, str) else "%.1e" % e
slabs = sorted({f.rsplit("_", 1)[0] for f in os.listdir(f"{O}/master")})
print("| Slab | Largest stress component | ANALYTIC, current CP2K master | ANALYTIC, pull request | MT, current CP2K master | MT, pull request | PERIODIC XYZ, current CP2K master | PERIODIC XYZ, pull request |")
print("|" + "---|"*8)
for s in slabs:
    r = read("pull_request", s, "ANALYTIC"); p = plane(s)
    big = "%.4f" % max(abs(r[0][i][j]) for i in p for j in p) if isinstance(r, tuple) else "-"
    e = [show(error(read(b, s, k), s)) for k in ("ANALYTIC", "MT", "PERIODIC") for b in ("master", "pull_request")]
    print(f"| {s} | {big} | " + " | ".join(e) + " |")
# ANALYTIC and MT have the same energy if the third cell vector is normal to the slab, so their analytical stress must agree
same = lambda a, b, p: max(abs(a[1][i][j] - b[1][i][j]) for i in p for j in p) < 1.0e-8
for build in ("master", "pull_request"):
    ok, n, bad = 0, 0, []
    for s in slabs:
        a, b = read(build, s, "ANALYTIC"), read("pull_request", s, "MT")
        if "tilted" in s: continue
        n += 1
        if isinstance(a, tuple) and isinstance(b, tuple) and same(a, b, plane(s)): ok += 1
        else: bad.append(s)
    name = {"master": "Current CP2K master", "pull_request": "Pull request"}[build]
    print(f"\n{name}: analytical stress of ANALYTIC agrees with MT within 1E-8 Ha in {ok} of {n} slabs. Not: {', '.join(bad) or 'none'}")
