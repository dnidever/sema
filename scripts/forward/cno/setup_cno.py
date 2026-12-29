"""Add atomic C and O windows to a joint-fit config and tie CO to C I and OH to O I.

For every star except the Sun (whose windows carry center-to-limb intensities), this prepares:

* the C/O-window syntheses of all its Jacobian, perturbed and current models (``<tag>_cno.npz``, made by
  ``synth_mol.sbatch`` with ``SUF=cno WMAX=9000``), and the merge ``<tag>_<sfx>.npz + _cno -> <tag>_<sfx>c.npz``;
* the optical comparison of the current model's C/O windows (``<cur>_cno_cmpw.json``), appended to the star's
  existing comparison as ``<cur>_<sfx>c_cmpw.json`` (``merge_cmpw.py``).

The C/O lines are appended to the end of the line list, so earlier line indices are unchanged.

Notes
-----
OH traces the oxygen not locked up in CO, so in the coolest giants a change in OH is not exactly a change in O.

Usage
-----
    python setup_cno.py ROOT CFG.json CNOLINES.csv OUT.json

Writes ``OUT.json`` (the new config), the combined line list (``<lines>_cno.csv``) and the job lists
``ROOT/models/giants/cno_{synth,merge,cmp,cmpmerge}_<stem>.txt``.
"""
import json
import os
import sys

import pandas as pd

OBS = dict(arcturus=("HIP69673", "ESPRESSO", "pix"))   # stars whose observation differs from giants.json


def star_jobs(st, nnodes, root, giants):
    """Make the job-list lines for one star and point its config entry at the merged C/O files.

    Parameters
    ----------
    st : dict
        The star's entry in the config's ``stars`` list. Modified in place: ``jac``, ``cur``, ``pert``, ``vt2`` and
        ``cmp`` are renamed to the merged C/O files.
    nnodes : int
        Number of Delta-T nodes (one perturbed model each).
    root : str
        SEMA repository root.
    giants : dict
        Star metadata from ``scripts/forward/giants.json``, keyed by name (``hip``, ``obs``, ``cont``).

    Returns
    -------
    dict of list of str
        Lines for the ``synth``, ``merge``, ``cmp`` and ``cmpmerge`` job lists.
    """
    L = {k: [] for k in ("synth", "merge", "cmp", "cmpmerge")}
    n, d = st["name"], st["dir"]
    sfx = st["cur"].rsplit("_", 1)[1].replace(".npz", "")          # suffix of the current files: amg or amgh
    tags = [st["jac"], st["cur"]] + [st["pert"].format(j=j) for j in range(nnodes)] + ([st["vt2"]] if st.get("vt2") else [])
    for t in dict.fromkeys(tags):                                   # unique, in order
        tag, v = t.replace(f"_{sfx}.npz", "").rsplit("_v", 1)
        L["synth"].append(f"{d} {tag} {v}")
        L["merge"].append(f"{d}/{tag}_v{v}_{sfx}.npz {d}/{tag}_v{v}_cno.npz {d}/{tag}_v{v}_{sfx}c.npz")
    hip, inst, cm = OBS.get(n) or (giants[n]["hip"], giants[n].get("obs", "ESPRESSO"), giants[n].get("cont", "pix"))
    tag, v = st["cur"].replace(f"_{sfx}.npz", "").rsplit("_v", 1)
    L["cmp"].append(f"{d} {tag}_v{v}_cno {os.path.join(root, 'data/obs', hip + '_' + inst + '.npz')} {cm}")
    L["cmpmerge"].append(f"{d}/{st['cmp']} {d}/{tag}_v{v}_cno_cmpw.json {d}/{tag}_v{v}_{sfx}c_cmpw.json")
    for k in ("jac", "cur", "pert", "vt2"):
        if st.get(k):
            st[k] = st[k].replace(f"_{sfx}.npz", f"_{sfx}c.npz")
    st["cmp"] = f"{tag}_v{v}_{sfx}c_cmpw.json"
    return L


def main(root, cfg_path, cno_lines, out):
    """Write the C/O config, the combined line list and the job lists.

    Parameters
    ----------
    root : str
        SEMA repository root.
    cfg_path : str
        Input joint-fit config (JSON).
    cno_lines : str
        C/O line list from ``make_cno_lines.py``.
    out : str
        Output config path; its file stem names the job lists.
    """
    stem = os.path.splitext(os.path.basename(out))[0]
    giants = {s["name"]: s for s in json.load(open(os.path.join(root, "scripts/forward/giants.json")))["stars"]}
    cfg = json.load(open(cfg_path))
    comb = cfg["lines"].replace(".csv", "_cno.csv")
    pd.concat([pd.read_csv(os.path.join(root, cfg["lines"])), pd.read_csv(cno_lines)], ignore_index=True).to_csv(
        os.path.join(root, comb), index=False)
    L = {k: [] for k in ("synth", "merge", "cmp", "cmpmerge")}
    for st in cfg["stars"]:
        if st["name"] == "sun":
            continue
        for k, v in star_jobs(st, len(cfg["nodes"]), root, giants).items():
            L[k] += v
    cfg["lines"] = comb
    cfg["mol"]["tie"].update({"CO": "C I", "OH": "O I"})
    json.dump(cfg, open(out, "w"), indent=1)
    gdir = os.path.join(root, "models/giants")
    for nm, lst in L.items():
        open(os.path.join(gdir, f"cno_{nm}_{stem}.txt"), "w").write("\n".join(lst) + "\n")
    print(len(L["synth"]), "synth tasks;", len(L["cmp"]), "stars; lines", comb, "ties", cfg["mol"]["tie"])


if __name__ == "__main__":
    main(*sys.argv[1:5])
