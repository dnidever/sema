"""Star x archive matrix for the GBS v3 benchmarks -> data/benchmarks.csv
Inputs (data/catalogs): gbs_v3.csv, eso_coverage.csv, pepsi_library.csv, igrins_library.csv, crirespop_targets.csv,
gbs42k_local_files.txt (our R42k GBS copies on Tempest), sparc_coverage.csv (Kitt Peak FTS, scripts/catalog/sparc_coverage.py)."""
import os, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
C = lambda f: os.path.join(ROOT, "data/catalogs", f)
g = pd.read_csv(C("gbs_v3.csv")); g["HD"] = g.HD.astype(str).str.strip()
g["key"] = [h if isinstance(h, str) and h else d for h, d in zip(g.HIP, g.HD)]
out = g[["Name", "HD", "HIP", "Teff", "e_Teff", "logg", "e_logg", "[Fe/H]", "loggSeis", "ThetaLD", "GBSV1", "GBSV2"]].copy()
out["seismic"] = g.loggSeis.notna()
e = pd.read_csv(C("eso_coverage.csv"))
for inst in ["ESPRESSO", "HARPS", "UVES", "FEROS", "CRIRES", "NIRPS"]:
    s = e[e.instrument_name == inst].set_index("HIP")
    out[f"eso_{inst}_n"] = g.key.map(s.n).fillna(0).astype(int).values
    out[f"eso_{inst}_snr"] = g.key.map(s.snrmax).round(0).values
p = pd.read_csv(C("pepsi_library.csv")).dropna(subset=["gbs_HD"]).set_index("gbs_HD")
out["pepsi_snr584"] = g.HD.map(p.snr_584).values
ig = pd.read_csv(C("igrins_library.csv")).dropna(subset=["gbs_HD"]).set_index("gbs_HD")
out["igrins"] = g.HD.isin(ig.index).values
cp = pd.read_csv(C("crirespop_targets.csv")).dropna(subset=["HD"])
out["crirespop"] = g.HD.isin(cp.HD).values
loc = [l.strip().split("_")[0] for l in open(C("gbs42k_local_files.txt")) if l.strip()]
out["local_gbs42k"] = g.key.isin(loc).values
known = {"HD124897": "Hinkle optical+IR atlases", "HD29139": "SpArc FTS H band", "HD22049": "SpArc FTS H band",
         "HD85503": "SpArc FTS H band", "HD83240": "CRIRES-POP"}
out["local_atlas"] = g.HD.map(known).fillna("").values
sp = pd.read_csv(C("sparc_coverage.csv")).set_index("star")
for c in ["n_hires", "n_<1.1um", "n_J", "n_H", "n_K", "n_>2.5um"]:
    out["sparc_" + c.replace("n_", "").replace("<1.1um", "lt1.1um").replace(">2.5um", "gt2.5um")] = g.key.map(sp[c]).fillna(0).astype(int).values
out["opt_hiR"] = (out.pepsi_snr584.notna()) | (out.eso_ESPRESSO_n > 0)
out["nir_hiR"] = (out.eso_CRIRES_n > 0) | out.igrins | out.crirespop | (out.local_atlas != "") | (out.sparc_hires > 0)
out["tier"] = np.where(out.opt_hiR & out.nir_hiR, 1, np.where(out.opt_hiR | (out.eso_HARPS_n + out.eso_UVES_n > 0), 2, 3))
out = out.sort_values(["tier", "Teff"])
out.to_csv(os.path.join(ROOT, "data/benchmarks.csv"), index=False)
print(len(out), "stars; tier counts:", out.tier.value_counts().sort_index().to_dict())
cool = out[(out.Teff < 5000)]
print("Teff<5000:", len(cool), "tier1:", (cool.tier == 1).sum())
print(out[out.tier == 1][["Name", "HD", "Teff", "logg", "[Fe/H]", "pepsi_snr584", "eso_ESPRESSO_n", "eso_CRIRES_n", "sparc_hires", "seismic"]].to_string())
