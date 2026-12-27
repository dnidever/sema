"""Lab-gf, LTE-safe line selection for the solar test, from the Gaia-ESO atomic data (Heiter+2021, VizieR
J/A+A/645/A106; data/linelists/ges_heiter2021.tsv.gz).
Kept: gfflag Y (accurate lab gf) and synflag Y or U (clean or mildly blended in the Sun/Arcturus), isotope/HFS
components of one line merged by wavelength; species considered LTE-safe in the solar photosphere:
  Fe II, Ti II, Cr II (majority ions), Fe I with E_low >= 2 eV (NLTE corrections <~0.03 dex in the Sun),
  Ni I, Si I, Ti I/Cr I/Ca I with E_low >= 2 eV (smaller NLTE effects than low-excitation lines of minority neutrals).
Strength index X = log gf + A(X) - 12 - theta*E_low (theta = 5040/5772) + log(lambda/5000): a proxy for
formation height (larger X forms higher); the real depth tags come from the forward model's Jacobian.
Output: data/linelists/sun_lines.csv."""
import os, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
t = pd.read_csv(os.path.join(ROOT, "data/linelists/ges_heiter2021.tsv.gz"), sep=";", comment="#", skiprows=[1, 2],
                skipinitialspace=True, dtype=str).dropna(how="all")
t.columns = [c.strip() for c in t.columns]
for c in ["Ion", "lambda", "loggf", "e_loggf", "Jlow", "Elow", "Jup", "Eup", "Isotope"]:
    t[c] = pd.to_numeric(t[c], errors="coerce")
for c in ["Element", "gfflag", "synflag", "r_loggf"]:
    t[c] = t[c].astype(str).str.strip()
A = dict(Fe=7.46, Ti=4.97, Cr=5.62, Ni=6.20, Si=7.51, Ca=6.30)          # Asplund+2021
t["species"] = t.Element + np.where(t.Ion == 1, " I", " II")
safe = ((t.species.isin(["Fe II", "Ti II", "Cr II", "Ni I", "Si I"])) |
        (t.species.isin(["Fe I", "Ti I", "Cr I", "Ca I"]) & (t.Elow >= 2.0)))
s = t[safe & (t.gfflag == "Y") & t.synflag.isin(["Y", "U"]) & t.Element.isin(list(A))].copy()
# merge HFS/isotope components (same species, within 0.02 A): keep summed gf, strongest component's wavelength
s = s.sort_values(["species", "lambda"])
grp = (s.groupby("species")["lambda"].diff().fillna(1.0) > 0.02).cumsum()
s["gf"] = 10 ** s.loggf
agg = s.groupby(grp).agg(species=("species", "first"), Element=("Element", "first"), Ion=("Ion", "first"),
                          wave_air=("lambda", lambda x: x.loc[s.loc[x.index, "gf"].idxmax()]), gf=("gf", "sum"),
                          e_loggf=("e_loggf", "max"), r_loggf=("r_loggf", "first"), synflag=("synflag", "first"),
                          Elow=("Elow", "first"), Eup=("Eup", "first"), ncomp=("lambda", "size"))
agg["loggf"] = np.log10(agg.gf); agg = agg.drop(columns="gf")
theta = 5040.0 / 5772.0
agg["X"] = agg.loggf + agg.Element.map(A) - 12 - theta * agg.Elow + np.log10(agg.wave_air / 5000.0)
# ionization: Fe II etc. are the majority ion, neutrals ~1e-3..1e-2 of the element (crude Saha offset at 5772 K)
agg.loc[agg.Ion == 1, "X"] += -1.5
agg = agg.sort_values("wave_air").reset_index(drop=True)
agg.to_csv(os.path.join(ROOT, "data/linelists/sun_lines.csv"), index=False, float_format="%.4f")
print(len(t), "GES lines;", len(agg), "selected")
print(agg.groupby("species").agg(n=("X", "size"), Xmin=("X", "min"), Xmax=("X", "max"), wmin=("wave_air", "min"),
                                 wmax=("wave_air", "max")).to_string())
print("synflag:", agg.synflag.value_counts().to_dict())
print("in IAG CLV range 4200-8000:", ((agg.wave_air > 4200) & (agg.wave_air < 7998)).sum())
