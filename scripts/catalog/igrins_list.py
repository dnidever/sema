"""IGRINS spectral library (Park+2018, J/ApJS/238/29, CfA VizieR mirror) matched to GBS v3 by position (30 arcsec)
-> data/catalogs/igrins_library.csv"""
import os, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
# the file holds tables 2, 5 and 6; take table 2 (the star list) only
txt = open(os.path.join(ROOT, "data/catalogs/igrins_library_vizier.tsv")).read().split("#Table")
L = [l for l in "".join(t for t in txt if t.startswith("\tJ_ApJS_238_29_table2")).splitlines(True)
     if not l.startswith("#") and l.strip() and not l.startswith("\tJ_")]
hdr = L[0].rstrip("\n").split(";")
d = pd.DataFrame([l.rstrip("\n").split(";") for l in L[3:]], columns=hdr)
for c in d.columns: d[c] = d[c].str.strip()
ra, de = pd.to_numeric(d._RA), pd.to_numeric(d._DE)
g = pd.read_csv(os.path.join(ROOT, "data/catalogs/gbs_v3.csv"))
def near(r, dd):
    """Nearest GBS v3 star to a position.

    Parameters
    ----------
    r : float
        Right ascension (deg, ICRS).
    dd : float
        Declination (deg, ICRS).

    Returns
    -------
    str or None
        HD name of the nearest GBS v3 star if it is within 30 arcsec, else None.
    """
    sep = np.hypot((g.RA_ICRS - r) * np.cos(np.radians(dd)), g.DE_ICRS - dd) * 3600
    i = sep.idxmin(); return g.HD[i] if sep[i] < 30 else None
d["gbs_HD"] = [near(r, dd) for r, dd in zip(ra, de)]
d.to_csv(os.path.join(ROOT, "data/catalogs/igrins_library.csv"), index=False)
print(len(d), "IGRINS stars;", d.gbs_HD.notna().sum(), "in GBS v3:", d.loc[d.gbs_HD.notna(), ["Name", "SpT", "gbs_HD"]].values.tolist())
