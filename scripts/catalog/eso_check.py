"""Check downloaded ESO phase-3 spectra against the batch list: every file present and readable, header OBJECT /
RA / DEC near the star, instrument, resolving power, S/N, wavelength range. Run with python -I (files are untrusted data).
usage: python -I eso_check.py LIST.csv RAWDIR OUT.csv"""
import sys, os, numpy as np, pandas as pd
from astropy.io import fits
lst, raw, out = sys.argv[1:4]
t = pd.read_csv(lst); rows = []
for _, r in t.iterrows():
    f = os.path.join(raw, r.instrument_name, r.star, r.dp_id + ".fits")
    d = dict(star=r.star, name=r["name"], dp_id=r.dp_id, inst=r.instrument_name, exists=os.path.exists(f))
    if d["exists"]:
        try:
            with fits.open(f, memmap=False) as h:
                p = h[0].header; d.update(object=p.get("OBJECT"), ra=p.get("RA"), dec=p.get("DEC"),
                                         specres=p.get("SPEC_RES"), snr=p.get("SNR"), wmin=p.get("WAVELMIN"),
                                         wmax=p.get("WAVELMAX"), prodcatg=p.get("PRODCATG"), size=os.path.getsize(f))
                d["sep"] = np.hypot((d["ra"] - r.s_ra) * np.cos(np.radians(r.s_dec)), d["dec"] - r.s_dec) * 3600 \
                    if d["ra"] is not None else np.nan
                d["nhdu"] = len(h); d["ok"] = True
        except Exception as e:
            d["ok"] = False; d["err"] = str(e)[:100]
    rows.append(d)
o = pd.DataFrame(rows); o.to_csv(out, index=False)
print(len(o), "listed;", o.exists.sum(), "present;", int(o.get("ok", pd.Series()).fillna(False).sum()), "readable;",
      round(o["size"].sum() / 2**20), "MB")
print(o.groupby("inst").agg(n=("dp_id", "size"), ok=("ok", "sum"), snr_med=("snr", "median"), R_med=("specres", "median")).to_string())
bad = o[(o.get("sep", 0) > 5) | ~o.get("ok", True).fillna(False).astype(bool)]
print("header position >5\" from archive position, or unreadable:", len(bad)); print(bad.head(10).to_string())
