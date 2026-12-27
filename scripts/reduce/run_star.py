"""Reduce one star (all instruments it has) from data/raw/eso -> data/obs, plus a QA figure.
usage: python -I run_star.py ROOT STAR   (ROOT = /home/group/davidnidever/sema; code in ROOT/code)"""
import sys, os, json, time
ROOT, STAR = sys.argv[1], sys.argv[2]
sys.path.insert(0, os.path.join(ROOT, "code"))
import numpy as np
from sema.obs import reduce as R
tell = R.Telluric(os.path.join(ROOT, "data/telluric"))
T = R.load_templates(os.path.join(ROOT, "data/templates"))
outdir = os.path.join(ROOT, "data/obs"); qadir = os.path.join(ROOT, "data/obs/qa"); os.makedirs(qadir, exist_ok=True)
res = {}
for inst in ("ESPRESSO", "UVES", "CRIRES"):
    fn = os.path.join(outdir, f"{STAR}_{inst}.npz")
    if os.path.exists(fn):
        print("exists", fn); continue
    t0 = time.time()
    r = R.reduce_star(STAR, inst, os.path.join(ROOT, "data/raw/eso"), outdir, tell, T)
    if r is None:
        continue
    fn, meta, wq, out = r
    res[inst] = (meta, wq, out)
    tl = [(f["file"], round(f.get("rv", np.nan), 3), f.get("drs_rv"), round(f["tell"]["s_w"], 2), round(f["tell"]["s_d"], 2), int(f["tell"]["R"]))
          for f in meta["files"]]
    print(inst, "rv %.3f" % meta["rv"], "files (rv, drs_rv, s_w, s_d, R):", tl, "%.0f s" % (time.time() - t0))
    for src in (0, 1, 2):
        s = wq["src"] == src
        if s.sum():
            print("   wavelength QA src", src, "n", s.sum(), "median dv %.3f  rms %.3f km/s" % (np.median(wq["dv"][s]), np.std(wq["dv"][s])))
# QA figure
if res:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(len(res), 2, figsize=(15, 3.2 * len(res)), squeeze=False, gridspec_kw=dict(width_ratios=[2, 1]))
    for i, (inst, (meta, wq, out)) in enumerate(res.items()):
        a = ax[i, 0]
        ok = (out["mask"] & (R.BAD | R.TELL)) == 0
        a.plot(out["w"], np.where(ok, out["f"], np.nan), lw=0.2, color="k")
        a.plot(out["w"], np.where(out["mask"] & R.TELL, out["f"], np.nan), lw=0.2, color="r")
        a.set_ylim(0, 1.3); a.set_title(f"{STAR} {inst}: RV {meta['rv']:.2f} km/s, {meta['nfiles']} files", fontsize=9)
        b = ax[i, 1]
        for src, c, lab in ((0, "C0", "vs Arcturus template"), (1, "C3", "vs telluric model (abs.)"), (2, "C2", "setting overlaps")):
            s = wq["src"] == src
            if s.sum():
                b.plot(wq["w"][s], wq["dv"][s], ".", color=c, label=lab)
        b.axhline(0, color="0.5", lw=0.6); b.set_ylim(-1.5, 1.5); b.set_ylabel("dv (km/s)"); b.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(qadir, f"{STAR}.png"), dpi=90)
