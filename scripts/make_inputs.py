#!/usr/bin/env python3
"""Write the CP2K inputs of the slab stress test set: analytical stress against finite differences (RUN_TYPE DEBUG)."""
import os, sys
import numpy as np
OUT = sys.argv[1]
Q = dict(H=1, C=4, N=5, O=6, B=3, Na=9, Cl=7, Mo=14, S=6)

def graphene_like(e1, e2, a, n, L):
    A = np.array([[a, 0, 0], [-a/2, a*np.sqrt(3)/2, 0]])
    at = []
    for i in range(n):
        for j in range(n):
            o = i*A[0] + j*A[1]
            at += [(e1, o + [0, 0, L/2]), (e2, o + (2*A[1] + A[0])/3 + [0, 0, L/2])]
    return [n*A[0], n*A[1], [0, 0, L]], at

def mos2(n, L):
    a, d = 3.18, 1.56
    A = np.array([[a, 0, 0], [-a/2, a*np.sqrt(3)/2, 0]])
    at = []
    for i in range(n):
        for j in range(n):
            o = i*A[0] + j*A[1]
            h = o + (2*A[1] + A[0])/3
            at += [("Mo", o + [0, 0, L/2]), ("S", h + [0, 0, L/2 + d]), ("S", h + [0, 0, L/2 - d])]
    return [n*A[0], n*A[1], [0, 0, L]], at

def water(L, B=(0, 8, 0)):
    at = [("O", [3.1, 4.0, L/2 - 0.2]), ("H", [3.95, 4.3, L/2 + 0.15]), ("H", [2.7, 3.3, L/2 + 0.3])]
    return [[7, 0, 0], B, [0, 0, L]], at

def nacl(L):
    a = 5.64
    at = []
    for k, z in enumerate((-a/4, a/4)):
        for x, y in ((0, 0), (0.5, 0.5)):
            for s, (dx, dy) in ((0, (0, 0)), (1, (0.5, 0))):
                at.append((("Na", "Cl")[(s + k) % 2], [(x+dx) % 1*a, y*a, L/2 + z + 0.05*s]))
    return [[a, 0, 0], [0, a, 0], [0, 0, L]], at

def polyacetylene(L):
    return [[2.457, 0, 0], [0, 9, 0], [0, 0, L]], [("C", [0, 7.83, L/2]), ("C", [1.13, 7.17, L/2]),
                                                 ("H", [-0.02, 8.92, L/2]), ("H", [1.15, 6.08, L/2])]

def rotate(cell_atoms, perm):
    c, at = cell_atoms
    c = np.array(c, float)[perm][:, perm]
    return c, [(e, np.array(r, float)[perm]) for e, r in at]

# name: (cell and atoms, periodic directions, k mesh, method)
S = {}
for L in (10, 15, 20):
    S[f"polyacetylene_L{L}"] = (polyacetylene(L), "XY", (5, 1, 1), "GPW")
    S[f"water_7x8_L{L}"] = (water(L), "XY", None, "GPW")
for L in (6, 8):
    S[f"water_7x8_L{L:02d}"] = (water(L), "XY", None, "GPW")
S["water_7x8_L15_oblique"] = (water(15, (2, 8, 0)), "XY", None, "GPW")
S["water_7x8_L10_tilted_C"] = (([[7, 0, 0], [0, 8, 0], [1.5, 0, 10]], water(10)[1]), "XY", None, "GPW")
S["water_7x8_L15_vacuum_y"] = (rotate(water(15), [0, 2, 1]), "XZ", None, "GPW")
S["water_7x8_L15_vacuum_x"] = (rotate(water(15), [2, 0, 1]), "YZ", None, "GPW")
S["water_7x8_L15_GAPW"] = (water(15), "XY", None, "GAPW")
S["graphene_1x1_L10"] = (graphene_like("C", "C", 2.46, 1, 10), "XY", (4, 4, 1), "GPW")
S["graphene_4x4_L10"] = (graphene_like("C", "C", 2.46, 4, 10), "XY", None, "GPW")
S["hBN_1x1_L15"] = (graphene_like("B", "N", 2.50, 1, 15), "XY", (4, 4, 1), "GPW")
S["hBN_4x4_L10"] = (graphene_like("B", "N", 2.50, 4, 10), "XY", None, "GPW")
S["MoS2_1x1_L15"] = (mos2(1, 15), "XY", (4, 4, 1), "GPW")
S["MoS2_3x3_L12"] = (mos2(3, 12), "XY", None, "GPW")
S["NaCl_two_layers_L16"] = (nacl(16), "XY", None, "GPW")
S["water_7x8_L10_GFN1-xTB"] = (water(10), "XY", None, "XTB")
S["water_7x8_L15_GFN1-xTB"] = (water(15), "XY", None, "XTB")

def write(name, solver):
    (cell, atoms), per, k, method = S[name]
    # atoms of the supercells are displaced from the symmetric sites (fixed seed), so that no stress component vanishes
    rng = np.random.default_rng(7)
    if "x3_" in name or "x4_" in name or "x1_" in name or "NaCl" in name:
        atoms = [(e, np.array(r) + rng.uniform(-0.05, 0.05, 3)) for e, r in atoms]
    p = "XYZ" if solver == "PERIODIC" else per
    kp = "" if k is None else f"    &KPOINTS\n      PARALLEL_GROUP_SIZE -1\n      SCHEME MONKHORST-PACK {k[0]} {k[1]} {k[2]}\n    &END KPOINTS\n"
    if method == "XTB":
        qs = "    &QS\n      METHOD XTB\n      &XTB\n        CHECK_ATOMIC_CHARGES F\n        DO_EWALD T\n        GFN_TYPE 1\n      &END XTB\n    &END QS\n"
        mg = xc = ""
    else:
        qs = f"    &QS\n      EPS_DEFAULT 1.0E-14\n      METHOD {method}\n    &END QS\n"
        mg = "    &MGRID\n      CUTOFF 600\n      REL_CUTOFF 60\n    &END MGRID\n"
        xc = "    &XC\n      &XC_FUNCTIONAL PBE\n      &END XC_FUNCTIONAL\n    &END XC\n"
    els = sorted({e for e, _ in atoms})
    kinds = "" if method == "XTB" else "".join(
        f"    &KIND {e}\n      BASIS_SET DZVP-MOLOPT-SR-GTH\n      POTENTIAL GTH-PBE-q{Q[e]}\n    &END KIND\n" for e in els)
    abc = "".join("      %s %14.8f %14.8f %14.8f\n" % (n, *v) for n, v in zip("ABC", cell))
    xyz = "".join("      %-2s %14.8f %14.8f %14.8f\n" % (e, *r) for e, r in atoms)
    txt = f"""&GLOBAL
  PRINT_LEVEL LOW
  PROJECT run
  RUN_TYPE DEBUG
&END GLOBAL

&DEBUG
  DEBUG_FORCES F
  DEBUG_STRESS_TENSOR T
  DX 0.001
  STOP_ON_MISMATCH F
&END DEBUG

&FORCE_EVAL
  METHOD Quickstep
  STRESS_TENSOR ANALYTICAL
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME POTENTIAL
{kp}{mg}    &POISSON
      PERIODIC {p}
      PSOLVER {solver}
    &END POISSON
{qs}    &SCF
      EPS_SCF 1.0E-8
      MAX_SCF 200
      SCF_GUESS ATOMIC
      &MIXING
        ALPHA 0.2
        BETA 0.5
        METHOD BROYDEN_MIXING
        NBROYDEN 8
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
{xc}  &END DFT
  &SUBSYS
    &CELL
{abc}      PERIODIC {p}
    &END CELL
    &COORD
{xyz}    &END COORD
{kinds}  &END SUBSYS
&END FORCE_EVAL
"""
    d = os.path.join(OUT, name, solver)
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "run.inp"), "w").write(txt)

for name in S:
    for solver in ("ANALYTIC", "MT", "PERIODIC"):
        write(name, solver)
print(len(S), "slabs")
