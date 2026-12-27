"""Fetch the Gaia FGK benchmark stars v3 table (Soubiran+2024, J/A+A/682/A145) from the CfA VizieR mirror
(the CDS site refuses scripted requests) -> data/catalogs/gbs_v3.csv"""
import io, os, urllib.request, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/682/A145&-out.max=1000&-out.all&-out.form=;"
raw = os.path.join(ROOT, "data/catalogs/gbs_v3_vizier.tsv")
if not os.path.exists(raw):
    urllib.request.urlretrieve(URL, raw)
L = [l for l in open(raw) if not l.startswith("#") and l.strip()]
hdr = L[0].rstrip("\n").split(";")
df = pd.DataFrame([l.rstrip("\n").split(";") for l in L[3:]], columns=hdr)
for c in df.columns:
    df[c] = df[c].str.strip()
    v = pd.to_numeric(df[c], errors="coerce")
    if v.notna().sum() >= 0.5 * (df[c] != "").sum() and (df[c] != "").any():
        df[c] = v
df.to_csv(os.path.join(ROOT, "data/catalogs/gbs_v3.csv"), index=False)
print(len(df), "stars")
