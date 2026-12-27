"""synspec on the RF windows for the given perturbed models. usage: synth.py MODDIR TAG..."""
import sys, os, io, shutil, tempfile, contextlib, numpy as np
SYN = os.path.expanduser("~/projects/synspec"); sys.path.insert(0, SYN + "/python")
os.environ["PATH"] = SYN + "/bin:" + os.environ["PATH"]
from synspec import synthesis
LD = SYN + "/python/synspec/linelists/"
LISTS = [LD + "gfATO.19.11", "/home/group/davidnidever/synspec/linelists_src/gfMOLgiantfix.20.11", LD + "gfTiO.20.11", LD + "H2O-8.20.11"]
WIN = dict(fe1weak=(6150.0, 6166.5), fe2=(6514.0, 6518.5), fe1strong=(5265.5, 5273.5), mgh=(5132.5, 5136.5),
           mgb=(5164.0, 5181.0), ohband=(15558.0, 15576.0))
md = sys.argv[1]
for tag in sys.argv[2:]:
    of = f"{md}/{tag}_spec.npz"
    if os.path.exists(of): continue
    res = {}
    for w, (w0, w1) in WIN.items():
        wd = tempfile.mkdtemp(prefix="rf", dir=os.environ.get("TMPDIR", "/tmp")); cwd = os.getcwd(); os.chdir(wd)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                flux, cont, wave = synthesis.do_synspec("a", f"{md}/{tag}.mod", LISTS, -0.52, 0.25, None, [w0, w1],
                                                        dw=-0.01, vmicro=1.74)
            res[w + "_w"] = wave; res[w + "_f"] = flux; res[w + "_c"] = cont
        finally:
            os.chdir(cwd); shutil.rmtree(wd, ignore_errors=True)
    np.savez(of + ".tmp.npz", **res); os.replace(of + ".tmp.npz", of)
    print(tag, "done", flush=True)
