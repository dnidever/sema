"""Thin the H-band molecular selection (select_lines.py BAND=h) to well separated features, and map its per-star
ok flags onto the optical reference names that the joint fit's mol.ref uses (one H reference per optical one):
alftau <- alfcet (gamsge, alfcet), 61cygb <- epsind, sun <- epseri, psiphe and arcturus as is.
usage: thin_h.py IN.csv OUT.csv [NMAX per molecule=90] [SEP A=6]"""
import sys, pandas as pd
T = pd.read_csv(sys.argv[1]); NMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 90; SEP = float(sys.argv[4]) if len(sys.argv) > 4 else 6.0
T = T.sort_values("ewbest", ascending=False); keep, n = [], {}
for i, r in T.iterrows():
    if n.get(r.species, 0) >= NMAX or any(abs(r.wave_air - T.wave_air[j]) < SEP for j in keep):
        continue
    keep.append(i); n[r.species] = n.get(r.species, 0) + 1
T = T.loc[keep].sort_values("wave_air").reset_index(drop=True)
MAP = dict(alftau="alfcet", **{"61cygb": "epsind"}, sun="epseri", psiphe="psiphe", arcturus="arcturus")
H = {f"okh_{s}": T[f"ok_{s}"] for s in set(MAP.values())}
T = T.drop(columns=[c for c in T.columns if c.startswith("ok_")])
for o, h in MAP.items():
    T[f"ok_{o}"] = H[f"okh_{h}"].values
T.to_csv(sys.argv[2], index=False)
print(len(T), "features", n, "| span", T.wave_air.min(), T.wave_air.max())
print({c: int(T[c].sum()) for c in T.columns if c.startswith("ok_")})
print(T.groupby("species").Elow.describe()[["min", "50%", "max"]].round(2).to_string())
