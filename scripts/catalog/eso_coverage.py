"""ESO archive phase-3 spectra around each GBS v3 star (ivoa.ObsCore RA/Dec box of +-90 arcsec, which uses the index
and is ~20x faster than a CONTAINS cone; bright high-proper-motion stars
move). Per star and instrument: count, max resolving power, max S/N, wavelength range.
-> data/catalogs/eso_coverage.csv"""
import os, io, time, numpy as np, urllib.parse, urllib.request, pandas as pd
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
TAP = "https://archive.eso.org/tap_obs/sync"
g = pd.read_csv(os.path.join(ROOT, "data/catalogs/gbs_v3.csv"))
out = os.path.join(ROOT, "data/catalogs/eso_coverage.csv")
done = set(pd.read_csv(out).HIP) if os.path.exists(out) else set()
rows = []
for _, s in g.iterrows():
    key = s.HIP if isinstance(s.HIP, str) and s.HIP else s.HD
    if key in done: continue
    d = 90 / 3600.;  # +-90": high-proper-motion stars (Arcturus 2"/yr) move ~40" since J2000
    dr = d / max(np.cos(np.radians(s.DE_ICRS)), 0.05)
    q = ("SELECT instrument_name, count(*) as n, max(em_res_power) as rmax, max(snr) as snrmax, "
         "min(em_min)*1e10 as wmin, max(em_max)*1e10 as wmax FROM ivoa.ObsCore WHERE dataproduct_type='spectrum' "
         f"AND s_dec BETWEEN {s.DE_ICRS-d} AND {s.DE_ICRS+d} AND s_ra BETWEEN {s.RA_ICRS-dr} AND {s.RA_ICRS+dr} "
         "GROUP BY instrument_name")
    data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
    for attempt in range(3):
        try:
            t = pd.read_csv(io.StringIO(urllib.request.urlopen(TAP, data, timeout=120).read().decode())); break
        except Exception as e:
            print(key, "retry", e); time.sleep(10)
    else:
        continue
    t.insert(0, "HIP", key)
    if len(t) == 0:
        t = pd.DataFrame([dict(HIP=key, instrument_name="none", n=0)])
    t.to_csv(out, mode="a", header=not os.path.exists(out), index=False)
    time.sleep(0.3)
print("done")
