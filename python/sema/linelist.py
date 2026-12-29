"""Line lists for SEMA windows: Gaia-ESO atomic data (Heiter+2021) in synspec's text format, plus molecules from a
synspec text molecular list (e.g. gfMOLsun.20).

synspec atomic text record: lambda(nm, air) code(Z.ion) loggf Elow(cm-1) Jlow Eup(cm-1) Jup log(Grad) log(GStark)
log(GvdW) INEXT ISQL ILQL IPQL ISQU ILQU IPQU; zeros mean classical damping. synspec takes GvdW only as log gamma6
(FWHM, rad/s per H atom, Kurucz convention at 10^4 K), so Gaia-ESO's Barklem ABO values (sigma.alpha, > 0) are
converted: gamma6 = 2 (4/pi)^(alpha/2) Gamma((4-alpha)/2) v0 sigma (vbar/v0)^(1-alpha), v0 = 1e6 cm/s,
vbar = sqrt(8kT/(pi mu)) for the atom-H reduced mass, T = 10^4 K (synspec then scales with T^0.3, not
T^((1-alpha)/2); the difference is <~0.05 dex over the solar photosphere)."""
import numpy as np, pandas as pd
from math import gamma as Gfun, pi, sqrt

EV2CM = 8065.544
SYM = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr "
       "Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt "
       "Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U").split()
MASS = [1.008, 4.003, 6.94, 9.012, 10.81, 12.011, 14.007, 15.999, 18.998, 20.180, 22.990, 24.305, 26.982, 28.085,
        30.974, 32.06, 35.45, 39.948, 39.098, 40.078, 44.956, 47.867, 50.942, 51.996, 54.938, 55.845, 58.933, 58.693,
        63.546, 65.38, 69.723, 72.630, 74.922, 78.971, 79.904, 83.798, 85.468, 87.62, 88.906, 91.224, 92.906, 95.95,
        97.0, 101.07, 102.91, 106.42, 107.87, 112.41, 114.82, 118.71, 121.76, 127.60, 126.90, 131.29, 132.91, 137.33,
        138.91, 140.12, 140.91, 144.24, 145.0, 150.36, 151.96, 157.25, 158.93, 162.50, 164.93, 167.26, 168.93, 173.05,
        174.97, 178.49, 180.95, 183.84, 186.21, 190.23, 192.22, 195.08, 196.97, 200.59, 204.38, 207.2, 208.98, 209.0,
        210.0, 222.0, 223.0, 226.0, 227.0, 232.04, 231.04, 238.03]
Z = {s: i + 1 for i, s in enumerate(SYM)}

def read_ges(path):
    t = pd.read_csv(path, sep=";", comment="#", skiprows=[1, 2], skipinitialspace=True, dtype=str).dropna(how="all")
    t.columns = [c.strip() for c in t.columns]
    for c in ["Ion", "lambda", "loggf", "Jlow", "Elow", "Jup", "Eup", "Rad-damp", "Sta-damp", "Vdw-damp"]:
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t["Element"] = t["Element"].str.strip()
    t = t[t.Element.isin(Z) & t["lambda"].notna() & t.loggf.notna()].copy()
    return t.sort_values("lambda").reset_index(drop=True)

def abo_loggamma6(abo, mass, T=1e4):
    sig = np.floor(abo); alpha = abo - sig
    a0 = 0.52917721e-8; k = 1.380649e-16; amu = 1.66053907e-24; v0 = 1e6
    mu = mass * 1.008 / (mass + 1.008) * amu
    vbar = np.sqrt(8 * k * T / (pi * mu))
    g = np.array([2 * (4 / pi) ** (a / 2) * Gfun((4 - a) / 2) for a in np.atleast_1d(alpha)])
    return np.log10(g * v0 * sig * a0 ** 2 * (vbar / v0) ** (1 - alpha))

def synspec_atomic(t):
    """Text records (fixed 102 characters) for the Gaia-ESO rows in t."""
    z = t.Element.map(Z).values
    code = z + (t.Ion.values - 1) / 100.0
    mass = np.array([MASS[i - 1] for i in z])
    gw = t["Vdw-damp"].values.astype(float)
    gw = np.where(gw > 0, abo_loggamma6(np.where(gw > 0, gw, 100.25), mass), np.nan_to_num(gw, nan=0.0))
    gr = np.nan_to_num(t["Rad-damp"].values.astype(float), nan=0.0)
    gs = np.nan_to_num(t["Sta-damp"].values.astype(float), nan=0.0)
    out = []
    for i in range(len(t)):
        r = t.iloc[i]
        el, eu = r.Elow * EV2CM, r.Eup * EV2CM
        jl = r.Jlow if np.isfinite(r.Jlow) else 0.0; ju = r.Jup if np.isfinite(r.Jup) else 0.0
        rec = ("%10.4f%7.2f%7.3f%12.3f%6.1f%12.3f%6.1f%7.2f%7.2f%7.2f 0 -1 -1 -1 -1 -1 -1"
               % (r["lambda"] / 10.0, code[i], r.loggf, el, jl, eu, ju, gr[i], gs[i], gw[i]))
        # the synspec wrapper finds the last wavelength by seeking 103 bytes from the end: 102 chars + newline
        out.append(rec.ljust(102))
    return out

def windows(waves, half=0.6):
    """Merged windows [lo, hi] around line wavelengths (A)."""
    w = np.sort(np.asarray(waves, float)); out = []
    for x in w:
        if out and x - half <= out[-1][1]:
            out[-1][1] = x + half
        else:
            out.append([x - half, x + half])
    return out

def molecular_lines(molfile, wins, pad=3.0):
    """Records of a synspec text molecular list (lambda in nm, sorted) falling in any window +- pad A."""
    lo = np.array([a for a, b in wins]) - pad; hi = np.array([b for a, b in wins]) + pad
    keep = {i: [] for i in range(len(wins))}
    with open(molfile) as f:
        for line in f:
            try:
                w = float(line.split(None, 1)[0]) * 10.0
            except ValueError:
                continue
            if w > hi.max():
                break
            k = np.nonzero((w >= lo) & (w <= hi))[0]
            for j in k:
                keep[j].append(line.rstrip("\n"))
    return keep

def binary_molecular_lines(binfile, wins, pad=3.0, rec=32):
    """Records (synspec text format) of a synple binary molecular list (`.11`: Fortran records of 4 float64,
    lambda in nm, code, log gf, Elow in cm^-1; sorted by lambda), e.g. ExoMol TiO gfTiO.20.11, in each window +- pad A."""
    dt = np.dtype([("m1", "<i4"), ("w", "<f8"), ("c", "<f8"), ("g", "<f8"), ("e", "<f8"), ("m2", "<i4")])
    assert rec == 32
    a = np.memmap(binfile, dtype=dt, mode="r")
    keep = {}
    for i, (lo, hi) in enumerate(wins):
        j0, j1 = np.searchsorted(a["w"], [(lo - pad) / 10.0, (hi + pad) / 10.0])
        r = np.array(a[j0:j1])
        keep[i] = ["%10.4f %9.2f %7.3f %11.3f" % (x["w"], x["c"], x["g"], x["e"]) for x in r]
    return keep

GES_GAP = (6850.0, 8480.0)       # the Gaia-ESO list (HR10/HR15/HR21 ranges) has no lines here

def binary_atomic_lines(binfile, a, b, pad=3.0, strong=30.0, hwin=60.0):
    """synspec text records from synple's binary gfATO.19.11 (Fortran records: 10 float64 = lambda(nm) code loggf
    Elow Jlow Eup Jup log Grad log GStark log GvdW, 7 int32 = INEXT ISQL ILQL IPQL ISQU ILQU IPQU), selected like
    the Gaia-ESO windows: lines within pad A of [a, b], strong lines (log gf > -1) within strong A, H within hwin A."""
    dt = np.dtype([("m1", "<i4"), ("f", "<f8", (10,)), ("i", "<i4", (7,)), ("m2", "<i4")])
    r = np.memmap(binfile, dtype=dt, mode="r"); w = r["f"][:, 0]
    j0, j1 = np.searchsorted(w, [(a - hwin) / 10.0, (b + hwin) / 10.0]); t = np.array(r[j0:j1])
    lam = t["f"][:, 0] * 10.0; code = t["f"][:, 1]; gf = t["f"][:, 2]
    sel = (((lam > a - pad) & (lam < b + pad)) | ((gf > -1) & (lam > a - strong) & (lam < b + strong)) |
           ((np.floor(code) == 1) & (lam > a - hwin) & (lam < b + hwin)))
    out = []
    for f, i in zip(t["f"][sel], t["i"][sel]):
        rec = ("%10.4f%7.2f%7.3f%12.3f%6.1f%12.3f%6.1f%7.2f%7.2f%7.2f" % tuple(f)) + "".join(" %d" % v for v in i)
        out.append(rec.ljust(102))
    return out
