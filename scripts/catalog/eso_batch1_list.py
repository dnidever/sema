"""Batch-1 ESO file list: tier-1 GBS v3 stars below 5200 K + Procyon. Per star: the 2 best-S/N ESPRESSO spectra, all
CRIRES(+) spectra and the 3 best-S/N UVES spectra (phase-3 1D products, ±90" box).
-> data/catalogs/eso_batch1.csv (star, dp_id, instrument, target_name, snr, R, wavelength range, size, access_url)"""
import io, os, time, urllib.parse, urllib.request, numpy as np, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
b = pd.read_csv(os.path.join(ROOT, "data/benchmarks.csv")); g = pd.read_csv(os.path.join(ROOT, "data/catalogs/gbs_v3.csv"))
key = lambda d: [h if isinstance(h, str) else x for h, x in zip(d.HIP, d.HD)]
g["key"] = key(g); b["key"] = key(b)
sel = b[((b.tier == 1) & (b.Teff < 5200)) | b.HD.isin(["HD61421"])].merge(g[["key", "RA_ICRS", "DE_ICRS"]], on="key")
rows = []
for _, s in sel.iterrows():
    d = 90 / 3600; dr = d / np.cos(np.radians(s.DE_ICRS))
    q = ("SELECT dp_id, instrument_name, target_name, s_ra, s_dec, snr, em_res_power, em_min*1e10 as wmin, "
         "em_max*1e10 as wmax, access_estsize, access_url, t_min FROM ivoa.ObsCore WHERE dataproduct_type='spectrum' "
         "AND instrument_name IN ('ESPRESSO','CRIRES','UVES') "
         f"AND s_dec BETWEEN {s.DE_ICRS-d} AND {s.DE_ICRS+d} AND s_ra BETWEEN {s.RA_ICRS-dr} AND {s.RA_ICRS+dr}")
    for a in range(4):
        try:
            t = pd.read_csv(io.StringIO(urllib.request.urlopen("https://archive.eso.org/tap_obs/sync", urllib.parse.urlencode(
                dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode(), timeout=120).read().decode())); break
        except Exception:
            time.sleep(15)
    else:
        print("failed", s.key); continue
    t["snr"] = pd.to_numeric(t.snr, errors="coerce").fillna(0)
    t["sep"] = np.hypot((t.s_ra - s.RA_ICRS) * np.cos(np.radians(s.DE_ICRS)), t.s_dec - s.DE_ICRS) * 3600
    pick = pd.concat([t[t.instrument_name == "ESPRESSO"].nlargest(2, "snr"), t[t.instrument_name == "CRIRES"],
                      t[t.instrument_name == "UVES"].nlargest(3, "snr")])
    pick.insert(0, "star", s.key); pick.insert(1, "name", s.Name if isinstance(s.Name, str) else s.HD)
    rows.append(pick); time.sleep(0.5)
out = pd.concat(rows)
out.to_csv(os.path.join(ROOT, "data/catalogs/eso_batch1.csv"), index=False)
print(len(out), "files,", round(out.access_estsize.sum() / 1024), "MB")
