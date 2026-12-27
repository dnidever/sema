"""Summary of the reduced spectra in data/obs: one row per star and instrument -> data/obs/summary.csv, plus a
figure of the wavelength QA for all stars (data/obs/qa/summary_wq.png).  usage: python -I summary.py ROOT"""
import sys, os, glob, json, numpy as np, pandas as pd
ROOT = sys.argv[1]; O = os.path.join(ROOT, "data/obs")
rows = []
for fn in sorted(glob.glob(os.path.join(O, "*_*.npz"))):
    z = np.load(fn); m = json.loads(z["meta"].item()); mk = z["mask"]; f, e = z["flux"], z["err"]
    good = (mk & (1 | 2 | 8)) == 0
    r = dict(star=m["star"], inst=m["inst"], nfiles=m["nfiles"], nseg=len(m["segments"]), npix=len(f),
             wmin=float(z["wave"].min()), wmax=float(z["wave"].max()), rv=m["rv"],
             rv_spread=float(np.ptp(m["rv_files"])) if len(m["rv_files"]) > 1 else np.nan,
             drs_rv=np.nanmedian([x.get("drs_rv", np.nan) for x in m["files"]]) if m["inst"] == "ESPRESSO" else np.nan,
             snr_med=float(np.nanmedian((f / e)[good])), f_bad=float((mk & 1 > 0).mean()), f_tellmask=float((mk & 2 > 0).mean()),
             f_tellcorr=float((mk & 4 > 0).mean()), f_clip=float((mk & 8 > 0).mean()),
             R_header=np.median([x["R_header"] for x in m["files"]]), R_tell=np.median([x["tell"]["R"] for x in m["files"]]),
             s_w_max=max(x["tell"]["s_w"] for x in m["files"]))
    dv = np.concatenate([x["tell"]["seg_dv"] for x in m["files"]])
    r["zp_shift_min"], r["zp_shift_max"] = float(dv.min()), float(dv.max())
    for src, lab in ((0, "tpl"), (1, "tell"), (2, "ovl")):
        s = z["wq_src"] == src
        r[f"dv_{lab}_med"] = float(np.median(z["wq_dv"][s])) if s.sum() else np.nan
        r[f"dv_{lab}_rms"] = float(np.std(z["wq_dv"][s])) if s.sum() > 1 else np.nan
        r[f"n_{lab}"] = int(s.sum())
    rows.append(r)
d = pd.DataFrame(rows)
d.to_csv(os.path.join(O, "summary.csv"), index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(d.groupby("inst")[["snr_med", "f_bad", "f_tellmask", "f_tellcorr", "f_clip", "rv_spread", "dv_tpl_rms", "dv_tell_rms", "dv_ovl_rms", "zp_shift_min", "zp_shift_max"]].median().round(3).to_string())
print()
p = d.pivot(index="star", columns="inst", values="rv").round(2)
p["drs_ESPRESSO"] = d[d.inst == "ESPRESSO"].set_index("star").drs_rv.round(2)
print(p.to_string())
print()
print(d[["star", "inst", "nfiles", "snr_med", "rv_spread", "dv_tpl_med", "dv_tpl_rms", "dv_ovl_rms", "zp_shift_min", "zp_shift_max", "f_clip", "R_tell"]].round(3).to_string())
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 1, figsize=(14, 5))
for fn in sorted(glob.glob(os.path.join(O, "*_*.npz"))):
    z = np.load(fn)
    for src, c in ((0, "C0"), (1, "C3"), (2, "C2")):
        s = z["wq_src"] == src
        ax.plot(z["wq_w"][s], z["wq_dv"][s], ".", ms=2, color=c, alpha=0.5)
ax.axhline(0, color="k", lw=0.5); ax.set_ylim(-2, 2); ax.set_xscale("log"); ax.set_xlabel("wavelength (A)"); ax.set_ylabel("dv (km/s)")
ax.set_title("Wavelength QA, all stars: blue = vs Arcturus template (chunk), red = vs tellurics (absolute, after zero point), green = setting overlaps")
fig.tight_layout(); fig.savefig(os.path.join(O, "qa/summary_wq.png"), dpi=100)
