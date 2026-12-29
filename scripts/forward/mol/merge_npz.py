"""Append the windows of a second flux synthesis (e.g. molecular features) to a first one, renumbering them.
usage: merge_npz.py A.npz B.npz OUT.npz   (both flux-only syntheses of the same model and vmicro)"""
import sys, numpy as np
a, b = np.load(sys.argv[1]), np.load(sys.argv[2]); out = {k: a[k] for k in a.files}
na = len(a["windows"]); out["windows"] = np.vstack([a["windows"], b["windows"]])
for k in b.files:
    if k.startswith("w") and "_" in k:
        i, rest = k[1:].split("_", 1); out[f"w{int(i) + na}_{rest}"] = b[k]
assert abs(float(a["vmicro"]) - float(b["vmicro"])) < 1e-6
np.savez(sys.argv[3] + ".tmp.npz", **out); import os; os.replace(sys.argv[3] + ".tmp.npz", sys.argv[3])
