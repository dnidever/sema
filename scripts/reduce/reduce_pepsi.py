"""Reduce the PEPSI library. usage: reduce_pepsi.py ROOT [KEY ...]  (skips existing outputs)."""
import sys, os, json, numpy as np, pandas as pd
ROOT = sys.argv[1]; sys.path.insert(0, os.path.join(ROOT, "code"))
from sema.obs.pepsi import reduce_one
from sema.obs.reduce import Telluric, load_templates
M = pd.read_csv(os.path.join(ROOT, "data/catalogs/pepsi_library_files_map.csv"))
if len(sys.argv) > 2:
    M = M[M.key.isin(sys.argv[2:])]
tell = Telluric(os.path.join(ROOT, "data/telluric")); T = load_templates(os.path.join(ROOT, "data/templates"))
out = os.path.join(ROOT, "data/obs")
for _, r in M.iterrows():
    if os.path.exists(os.path.join(out, f"{r.key}_PEPSI.npz")):
        continue
    fn = os.path.join(ROOT, "data/raw/pepsi/cont_v2", r.basename + ".awl.all6")
    try:
        m = reduce_one(fn, r.key, r.pepsi_name, out, tell, T)
        t = m["tell"]
        print(f'{r.key:16s} {r.pepsi_name:10s} rv={m["rv"]:+8.2f} cc={m["rv_cc"]:.2f} snr={m["snr_median"]:6.0f} wq={m["wq_median"]:+.2f}/{m["wq_rms"]:.2f} '
              f'tell dv={t.get("dv_tell", np.nan):+.1f} bands={np.round(t.get("dv_tell_bands", []), 1).tolist()} s_d={t.get("s_d")} s_w={t.get("s_w", 0):.1f} '
              f'mask={m["frac_tell_masked"]:.3f} cor={m["frac_tell_corrected"]:.3f}', flush=True)
    except Exception as e:
        print(r.key, "FAILED", repr(e), flush=True)
