"""Line-selection syntheses for molecular features: flux spectra of one model over the band regions, with
different subsets of the line list, to tell where a molecule dominates.
usage: select_synth.py ROOT MODEL.mod VMICRO OUTDIR VARIANT [VARIANT ...]
VARIANT: all (atoms + all molecules + TiO) | atoms (no molecules) | <MOL> (atoms + that molecule only), MOL one of
TiO MgH CN C2 CH VO CaH OH CO. env REGSET=opt (default) | h (1.46-1.78 um; atoms from gfATO.19) | k (2.285-2.344 um, 12CO only). Spectra are synthesized in 10 A chunks; OUTDIR/<VARIANT>.npz holds wave, F (normalized).
Line lists as in synth_windows.py (Gaia-ESO atoms within 3 A plus strong lines within 30 A and H within 60 A;
gfMOLsun.20; ExoMol TiO), built once per chunk into OUTDIR/../lists/."""
import sys, os, numpy as np
ROOT, MOD, VMIC, OUT = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]; VARS = sys.argv[5:]
sys.path.insert(0, os.path.join(ROOT, "code"))
from sema.linelist import GES_GAP, binary_atomic_lines, read_ges, synspec_atomic, molecular_lines, binary_molecular_lines
from sema.synth import synth
REGS = dict(opt=[(5100, 5220), (5440, 5470), (5840, 5870), (6150, 6200), (6640, 6680), (7050, 7160)],
            h=[(14600, 17800)],                    # CRIRES+ H1559 + H1582
            k=[(22850, 23440)])                    # CRIRES+ K: 12CO 2-0 and 3-1 heads, blueward of the 13CO 2-0 head (23448 A)
REG = REGS[os.environ.get("REGSET", "opt")]
CODES = dict(TiO=822, MgH=112, CN=607, C2=606, CH=106, VO=823, CaH=120, OH=108, CO=608)
GFATO = "/home/group/davidnidever/synspec/linelists_src/gfATO.19.11"   # atoms in the Gaia-ESO gap 6850-8480 A
TIO = "/home/group/davidnidever/synspec/linelists_src/gfTiO.20.11"
MOL = "/home/group/davidnidever/synspec/linelists_src/gfMOLsun.20"
CH = [(a, min(a + 10, b)) for a, b in REG for a in range(a, b, 10)]
LD = os.path.join(os.path.dirname(OUT.rstrip("/")), "lists"); os.makedirs(LD, exist_ok=True); os.makedirs(OUT, exist_ok=True)
if not os.path.exists(os.path.join(LD, "done")):
    g = read_ges(os.path.join(ROOT, "data/linelists/ges_heiter2021.tsv.gz")); lam = g["lambda"]
    mol = molecular_lines(MOL, CH); tio = binary_molecular_lines(TIO, CH)
    for i, (a, b) in enumerate(CH):
        sel = (((lam > a - 3) & (lam < b + 3)) | ((g.loggf > -1) & (lam > a - 30) & (lam < b + 30)) |
               ((g.Element == "H") & (lam > a - 60) & (lam < b + 60)))
        recs = synspec_atomic(g[sel]) if not ((a > GES_GAP[0] and b < GES_GAP[1]) or a > 8950) else binary_atomic_lines(GFATO, a, b)
        open(os.path.join(LD, f"c{i:03d}.atom"), "w").write("\n".join(recs) + "\n")
        m = sorted(mol[i] + tio[i], key=lambda r: float(r.split()[0]))
        open(os.path.join(LD, f"c{i:03d}.mol"), "w").write("\n".join(m) + "\n")
    open(os.path.join(LD, "done"), "w").write("ok\n")
def mol_subset(i, var):
    """Write the molecular line list of one chunk for a variant.

    Parameters
    ----------
    i : int
        Chunk index.
    var : str
        ``all`` (every molecule), ``atoms`` (none) or a molecule name in ``CODES``.

    Returns
    -------
    str
        Path of a temporary molecular list in ``$TMPDIR`` (a dummy weak C2 line if empty, since synspec needs one).
    """
    m = open(os.path.join(LD, f"c{i:03d}.mol")).read().splitlines()
    if var == "all":
        keep = m
    else:
        keep = [r for r in m if int(float(r.split()[1])) == CODES[var]] if var != "atoms" else []
    keep = keep or ["%10.4f  606.00  -9.999       0.000" % ((CH[i][0] + CH[i][1]) / 20.0)]   # synspec needs a molecule file
    fn = os.path.join(os.environ.get("TMPDIR", "/tmp"), f"sel_{os.getpid()}_{i}.mol"); open(fn, "w").write("\n".join(keep) + "\n")
    return fn
for var in VARS:
    o = os.path.join(OUT, f"{var}.npz")
    if os.path.exists(o):
        continue
    W, F = [], []
    for i, (a, b) in enumerate(CH):
        fn = mol_subset(i, var)
        r = synth(MOD, a, b, [os.path.join(LD, f"c{i:03d}.atom"), fn], vmicro=VMIC)
        os.remove(fn); k = (r["wave"] >= a) & (r["wave"] < b)
        W.append(r["wave"][k]); F.append((r["flux"] / r["cont"])[k].astype(np.float32))
    np.savez(o + ".tmp.npz", wave=np.concatenate(W), F=np.concatenate(F), chunks=np.array(CH), var=var)
    os.replace(o + ".tmp.npz", o); print("done", o, flush=True)
