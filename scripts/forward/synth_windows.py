"""synspec intensities at the 14 IAG mu values and flux, on the solar line windows, for one model.
usage: synth_windows.py ROOT MODEL.mod OUT.npz [VMICRO]   (env MUS=none: flux only, for stars other than the Sun;
env WHALF: window half-width around each line in A, default 0.6; wider windows get their own line-list directory)
Line lists per window are built once into ROOT/models/linelists_sun/ (Gaia-ESO atoms: all lines within 3 A of the
window, strong lines (log gf > -1) within 30 A, H within 60 A; molecules from gfMOLsun.20 within 3 A;
env TIO=path to gfTiO.20.11 adds ExoMol TiO within 3 A, in a separate _tio line-list directory;
env LINES=another target-line csv (e.g. data/linelists/mol_lines.csv): windows around those lines, own line-list dir)."""
import sys, os, json, numpy as np, pandas as pd
ROOT, MOD, OUT = sys.argv[1:4]; VMIC = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
sys.path.insert(0, os.path.join(ROOT, "code"))
from sema.linelist import GES_GAP, binary_atomic_lines, read_ges, windows, synspec_atomic, molecular_lines, binary_molecular_lines
from sema.synth import synth
MUS = [1.00, 0.99, 0.98, 0.97, 0.95, 0.90, 0.80, 0.70, 0.60, 0.50, 0.40, 0.35, 0.30, 0.20]
if os.environ.get("MUS", "") == "none":
    MUS = None
WHALF = float(os.environ.get("WHALF", "0.6"))
GFATO = "/home/group/davidnidever/synspec/linelists_src/gfATO.19.11"   # atoms in the Gaia-ESO gap 6850-8480 A
TIO = os.environ.get("TIO", "")      # path to the ExoMol TiO binary list (gfTiO.20.11): adds TiO to every window
LINES = os.environ.get("LINES", "data/linelists/sun_lines.csv")   # target-line list (windows are built around it)
TAG = "sun" if LINES.endswith("sun_lines.csv") else os.path.splitext(os.path.basename(LINES))[0]
LD = os.path.join(ROOT, f"models/linelists_{TAG}" + ("" if WHALF == 0.6 else f"_w{WHALF:g}") + ("_tio" if TIO else ""))
os.makedirs(LD, exist_ok=True)
L = pd.read_csv(os.path.join(ROOT, LINES)); L = L[L.tell_free]
W = windows(L.wave_air.values, half=WHALF)
if not os.path.exists(os.path.join(LD, "done")):
    g = read_ges(os.path.join(ROOT, "data/linelists/ges_heiter2021.tsv.gz"))
    mol = molecular_lines("/home/group/davidnidever/synspec/linelists_src/gfMOLsun.20", W)
    if TIO:
        tio = binary_molecular_lines(TIO, W)
        mol = {i: sorted(mol[i] + tio[i], key=lambda r: float(r.split()[0])) for i in mol}
    for i, (a, b) in enumerate(W):
        lam = g["lambda"]
        sel = (((lam > a - 3) & (lam < b + 3)) | ((g.loggf > -1) & (lam > a - 30) & (lam < b + 30)) |
               ((g.Element == "H") & (lam > a - 60) & (lam < b + 60)))
        recs = synspec_atomic(g[sel]) if not ((a > GES_GAP[0] and b < GES_GAP[1]) or a > 8950) else binary_atomic_lines(GFATO, a, b)
        open(os.path.join(LD, f"w{i:03d}.atom"), "w").write("\n".join(recs) + "\n")
        m = mol[i] or ["%10.4f  606.00  -9.999       0.000" % ((a + b) / 20.0)]   # a dummy weak C2 line if empty
        open(os.path.join(LD, f"w{i:03d}.mol"), "w").write("\n".join(m) + "\n")
    json.dump(dict(windows=W), open(os.path.join(LD, "windows.json"), "w"))
    open(os.path.join(LD, "done"), "w").write("ok\n")
if os.path.exists(OUT):
    sys.exit(0)
res = dict(windows=np.array(W), mus=np.array(MUS if MUS else []), vmicro=VMIC)
WMAX = float(os.environ.get("WMAX", "1e9"))      # skip windows beyond the observed range
for i, (a, b) in enumerate(W):
    if a > WMAX:
        continue
    r = synth(MOD, a, b, [os.path.join(LD, f"w{i:03d}.atom"), os.path.join(LD, f"w{i:03d}.mol")], vmicro=VMIC, mus=MUS)
    if MUS:
        res[f"w{i}_wave"] = r["wave_I"]; res[f"w{i}_I"] = (r["I"] / r["Ic"]).astype(np.float32)
        res[f"w{i}_Ic"] = r["Ic"][len(r["Ic"]) // 2].astype(np.float32)
    res[f"w{i}_fwave"] = r["wave"]; res[f"w{i}_F"] = (r["flux"] / r["cont"]).astype(np.float32)
np.savez(OUT + ".tmp.npz", **res); os.replace(OUT + ".tmp.npz", OUT)
print("done", OUT, len(W), "windows", flush=True)
