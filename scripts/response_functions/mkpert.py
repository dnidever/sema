"""Perturbed copies of a MARCS-format model: T *= 1 +- 0.005 * hat(lgTauR - c, 0.25 dex) at fixed Pg, Pe from
GiantLayers LTE chemistry. usage: mkpert.py BASE.mod OUTDIR IBIN  (IBIN = -1: base with recomputed Pe)"""
import sys, os, numpy as np
from giantlayers.lte_chemistry import Thermochemistry
SYM = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr "
       "Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt "
       "Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U").split()
CENTERS = np.round(np.arange(-5.0, 1.01, 0.25), 2)
base, out, ib = sys.argv[1], sys.argv[2], int(sys.argv[3])
L = open(base).read().splitlines()
ia = [k for k, l in enumerate(L) if l.startswith("Logarithmic chemical number abundances")][0]
ab = [float(x) for l in L[ia + 1:ia + 11] for x in l.split()]
n = int([l for l in L if "Number of depth points" in l][0].split()[0])
i0 = [k for k, l in enumerate(L) if "lgTauR" in l][0] + 1
try:
    chem = Thermochemistry(extend_to=20000.0)
except TypeError:
    chem = Thermochemistry()
abd = {s: a for s, a in zip(SYM, ab) if s in chem.atoms and a > -20}
def write(sign, tag):
    """Write one perturbed model.

    T is multiplied by 1 + sign * 0.005 * w, where w is a hat function of half-width 0.25 dex around
    ``CENTERS[ib]`` (w = 0 everywhere for ib < 0); Pe is recomputed from GiantLayers LTE chemistry at fixed Pg.

    Parameters
    ----------
    sign : int
        +1 or -1.
    tag : str
        Output name: ``<OUTDIR>/<tag>.mod``.
    """
    M = list(L)
    for k in range(n):
        f = M[i0 + k].split()
        lt, T, Pg = float(f[1]), float(f[4]), float(f[6])
        w = 0.0 if ib < 0 else max(0.0, 1 - abs(lt - CENTERS[ib]) / 0.25)
        T2 = T * (1 + sign * 0.005 * w)
        st = chem.solve(min(T2, chem.temperatures[-1]), Pg, abd)
        Pe = st.electron_density * 1.380649e-16 * T2
        f[4] = "%.2f" % T2; f[5] = "%.4E" % Pe
        M[i0 + k] = " " + " ".join(f)
    open(f"{out}/{tag}.mod", "w").write("\n".join(M) + "\n")
os.makedirs(out, exist_ok=True)
if ib < 0:
    write(0, "base")
else:
    write(+1, f"p{ib:02d}"); write(-1, f"m{ib:02d}")
