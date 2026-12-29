"""Mg I lines to tie the MgH band to (Gaia-ESO, Heiter+2021): the optical lines with synflag Y/U that lie inside the
ESPRESSO range and > 2.5 A from every line already in the joint fit. All have gfflag U (no accurate lab gf in the
GES grading), so they get a 0.10 dex gf prior. The Mg b lines (gfflag Y) are too saturated for the EW fit.
usage: make_mg_lines.py ROOT  ->  data/linelists/mg_lines_v1.csv"""
import sys, os, numpy as np, pandas as pd
ROOT = sys.argv[1]
t = pd.read_csv(os.path.join(ROOT, "data/linelists/ges_heiter2021.tsv.gz"), sep=";", comment="#", skiprows=[1, 2],
                skipinitialspace=True, dtype=str).dropna(how="all")
t.columns = [c.strip() for c in t.columns]
for c in ["Ion", "lambda", "loggf", "e_loggf", "Elow", "Eup"]:
    t[c] = pd.to_numeric(t[c], errors="coerce")
for c in ["Element", "gfflag", "synflag", "r_loggf"]:
    t[c] = t[c].astype(str).str.strip()
m = t[(t.Element == "Mg") & (t.Ion == 1) & t.gfflag.isin(["Y", "U"]) & t.synflag.isin(["Y", "U"]) &
      (t["lambda"] > 5200) & (t["lambda"] < 7800)].copy()
have = pd.read_csv(os.path.join(ROOT, "data/linelists/sun_mol_lines_v1.csv")).wave_air.values
m = m[[np.min(np.abs(have - w)) > 2.5 for w in m["lambda"]]]
o = pd.DataFrame(dict(species="Mg I", Element="Mg", Ion=1, wave_air=m["lambda"].values, e_loggf=0.10,
                      r_loggf=m.r_loggf.values, synflag=m.synflag.values, Elow=m.Elow.values, Eup=m.Eup.values, ncomp=1,
                      loggf=m.loggf.values))
o["X"] = o.loggf + 7.55 - 12 - (5040 / 5772) * o.Elow + np.log10(o.wave_air / 5000) - 1.5
o["n_tell_px"] = 0; o["tell_free"] = True
o.to_csv(os.path.join(ROOT, "data/linelists/mg_lines_v1.csv"), index=False, float_format="%.4f")
print(o[["wave_air", "loggf", "Elow", "synflag", "X"]].to_string())
