"""H-band (1.45-1.82 um) solar target lines with laboratory gf from NIST ASD (graded), for the NSO disk-centre atlas.
usage: select_lines_ir.py ROOT  -> ROOT/data/linelists/sun_lines_ir.csv
Each NIST line is matched to its record in synspec's gfATO.19 H-band slice (same species, |dlambda| < 0.06 A, same
lower level within 2 cm-1), which supplies the damping constants; the window line lists then use the NIST gf for it.
Kept: grade A..C (<= 25% in gf, i.e. <= 0.1 dex; also D+ / D flagged), observed NSO depth 0.03-0.70 at the line, no
NSO bad pixel and atmospheric T > 0.95 within +-0.6 A, and no other gfATO atomic line (with laboratory levels; predicted lines excluded) within +-0.3 A whose strength
index X = log gf + log eps - 5040/5000 * Elow(eV) comes within 1 dex of the target's (X: a rough solar strength)."""
import sys, os, glob, re, numpy as np, pandas as pd
ROOT = sys.argv[1]
LD = os.path.join(ROOT, "data/linelists")
EPS = {1: 12.0, 6: 8.43, 7: 7.83, 8: 8.69, 11: 6.24, 12: 7.60, 13: 6.45, 14: 7.51, 16: 7.12, 19: 5.03, 20: 6.34, 22: 4.95,
       23: 3.93, 24: 5.64, 25: 5.43, 26: 7.50, 27: 4.99, 28: 6.22, 29: 4.19}
ION = {"I": 0, "II": 1}
Z = {"C": 6, "O": 8, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "S": 16, "K": 19, "Ca": 20, "Ti": 22, "V": 23, "Cr": 24,
     "Mn": 25, "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29}
num = lambda s: pd.to_numeric(s.astype(str).str.replace('"', '').str.replace(r"[^0-9.eE+-]", "", regex=True), errors="coerce")
rows = []
for fn in sorted(glob.glob(os.path.join(LD, "nist_ir", "*.tsv"))):
    el, ion = os.path.basename(fn)[:-4].split("_")
    if open(fn).read(1) == "<":          # NIST error page (no lines in range)
        continue
    t = pd.read_csv(fn, sep="\t", dtype=str)
    t.columns = [c.strip() for c in t.columns]
    w = num(t["obs_wl_air(A)"]); w = w.where(w > 0, num(t["ritz_wl_air(A)"]))
    d = pd.DataFrame(dict(wave_air=w, loggf=num(t["log_gf"]), acc=t["Acc"].astype(str).str.replace('"', '').str.strip(),
                          elow=num(t["Ei(cm-1)"]), eup=num(t["Ek(cm-1)"]),
                          ref=t.get("tp_ref", "").astype(str).str.replace('"', '')))
    d["species"] = f"{el} {ion}"; d["code"] = Z[el] + ION[ion] / 100.0
    rows.append(d[np.isfinite(d.loggf) & np.isfinite(d.wave_air) & np.isfinite(d.elow)])
N = pd.concat(rows, ignore_index=True)
N = N[(N.wave_air > 14500) & (N.wave_air < 18180)]
print("NIST lines with gf:", len(N), " by grade:", N.acc.value_counts().to_dict())
GOOD = {"AAA", "AA", "A+", "A", "B+", "B", "C+", "C"}
N["grade_ok"] = N.acc.isin(GOOD)
N = N[N.grade_ok | N.acc.isin({"D+", "D"})].reset_index(drop=True)
# gfATO H-band slice (synspec text records, wavelengths in nm air)
G = pd.read_fwf(os.path.join(LD, "gfATO19_hband.txt"), widths=[10, 7, 7, 12, 6, 12, 6, 7, 7, 7], header=None,
                names=["wnm", "code", "loggf", "elow", "jlo", "eup", "jup", "gr", "gs", "gw"])
G["wave"] = G.wnm * 10; G["eabs"] = G.elow.abs(); G["pred"] = (G.elow < 0) | (G.eup < 0); G["X"] = G.loggf + G.code.astype(int).map(EPS).fillna(3.0) - G.eabs / 8065.54
gw = G.wave.values
mi = []
for k, r in N.iterrows():
    i0, i1 = np.searchsorted(gw, [r.wave_air - 0.3, r.wave_air + 0.3])
    c = G.iloc[i0:i1]; c = c[(np.abs(c.code - r.code) < 0.001) & (np.abs(c.eabs - r.elow) < 5.0)]
    mi.append(c.index[np.argmin(np.abs(c.wave - r.wave_air))] if len(c) else -1)
N["gfato_idx"] = mi
print("matched to gfATO:", (N.gfato_idx >= 0).sum(), "of", len(N))
N = N[N.gfato_idx >= 0].reset_index(drop=True)
N["gfato_loggf"] = G.loggf.values[N.gfato_idx]; N["gw"] = G.gw.values[N.gfato_idx]; N["gr"] = G.gr.values[N.gfato_idx]
N["gs"] = G.gs.values[N.gfato_idx]
N["X"] = N.loggf + N.code.astype(int).map(EPS) - N.elow / 8065.54
# isolation against other gfATO lines
iso = []
for k, r in N.iterrows():
    i0, i1 = np.searchsorted(gw, [r.wave_air - 0.3, r.wave_air + 0.3])
    c = G.iloc[i0:i1].drop(index=r.gfato_idx, errors="ignore"); c = c[~c.pred]   # predicted lines: positions unknown
    iso.append(bool((c.X < r.X - 1).all()))
N["isolated"] = iso
# observed NSO checks
z = np.load(os.path.join(ROOT, "data/obs/sun/sun_nso_dc.npz"))
w, f, m, T = z["wave"], z["flux"], z["mask"], z["tell"]
dep, tok = [], []
for x in N.wave_air:
    s = (w > x - 0.6) & (w < x + 0.6); c = (w > x - 0.05) & (w < x + 0.05)
    tok.append(bool(s.sum() > 20 and (m[s] & 1 == 0).all() and T[s].min() > 0.95))
    dep.append(float(1 - f[c].min()) if c.any() else np.nan)
N["nso_depth"] = dep; N["tell_ok"] = tok
N["use"] = N.grade_ok & N.isolated & N.tell_ok & (N.nso_depth > 0.03) & (N.nso_depth < 0.70)
N = N.sort_values("wave_air").reset_index(drop=True)
N.to_csv(os.path.join(LD, "sun_lines_ir.csv"), index=False)
U = N[N.use]
print("kept:", len(U), U.species.value_counts().to_dict())
print("  grade:", U.acc.value_counts().to_dict(), " NIST-gfATO loggf median %.3f rms %.3f" % (np.median(U.loggf - U.gfato_loggf), np.std(U.loggf - U.gfato_loggf)))
print("  failures: grade %d, isolation %d, telluric %d, depth %d" % ((~N.grade_ok).sum(), (~N.isolated).sum(), (~N.tell_ok).sum(),
      (~((N.nso_depth > 0.03) & (N.nso_depth < 0.70))).sum()))
