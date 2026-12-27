"""Kitt Peak Mayall FTS archive (SpArc) spectra of each GBS v3 star: JSON search API, 60" cone (no login needed).
Per star: number of spectra, high-res count, wavenumber coverage (cm-1) -> data/catalogs/sparc_spectra.csv (one row
per spectrum) and data/catalogs/sparc_coverage.csv (per star)."""
import os, json, time, urllib.request, urllib.parse, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
API = "https://sparc.sca.iu.edu/search/dosearch?"
g = pd.read_csv(os.path.join(ROOT, "data/catalogs/gbs_v3.csv"))
rows = []
for _, s in g.iterrows():
    key = s.HIP if isinstance(s.HIP, str) and s.HIP else s.HD
    q = dict(table="spectra", pp=1000, sorting="id.ASC", RA=s.RA_ICRS, DEC=s.DE_ICRS, radius=60, radius_unit="arcsec",
             postype="cone", searchbool="AND", uncertdate=1, p=1)
    req = urllib.request.Request(API + urllib.parse.urlencode(q), headers={"User-Agent": "Mozilla/5.0"})
    for a in range(3):
        try:
            d = json.loads(urllib.request.urlopen(req, timeout=120).read().decode()); break
        except Exception:
            time.sleep(10)
    else:
        print("failed", key); continue
    for r in d.get("Rows", []):
        rows.append(dict(star=key, id=int(r["id"]), object=r["OBJECT"], filename=r["filename"], date=r["DATE-OBS"],
                         sig_min=float(r["minwave"]), sig_max=float(r["maxwave"]), lowres=int(r["lowres"])))
    time.sleep(0.5)
t = pd.DataFrame(rows)
t.to_csv(os.path.join(ROOT, "data/catalogs/sparc_spectra.csv"), index=False)
# summary (re-runnable from the saved table)

t = t[(t.sig_min > 0) & (t.sig_max > t.sig_min)].copy()
t["band"] = pd.cut(1e4 / ((t.sig_min + t.sig_max) / 2), [0, 1.1, 1.35, 1.85, 2.5, 6], labels=["<1.1um", "J", "H", "K", ">2.5um"])
hi = t[t.lowres == 0]
c = hi.groupby("star").agg(n_hires=("id", "size"), lam_min_um=("sig_max", lambda x: 1e4 / x.max()),
                           lam_max_um=("sig_min", lambda x: 1e4 / x.min()))
for b in ["<1.1um", "J", "H", "K", ">2.5um"]:
    c[f"n_{b}"] = hi[hi.band == b].groupby("star").size()
c = c.fillna(0)
c.to_csv(os.path.join(ROOT, "data/catalogs/sparc_coverage.csv"))
print(len(t), "spectra;", t.star.nunique(), "stars;", c.shape[0], "with high-res spectra")
print(c.sort_values("n_hires", ascending=False).head(25).to_string())
