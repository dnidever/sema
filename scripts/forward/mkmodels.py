"""Model atmospheres at a prescribed T(tau_R): T_base + Delta T, where Delta T is piecewise linear in log tau_R
through node values. GiantLayers solves only hydrostatic equilibrium, radiative transfer (for g_rad, P_rad) and
convection diagnostics at that fixed T (Atmosphere.resample); its radiative-equilibrium iteration is replaced.
Run with the GiantLayers env. usage: mkmodels.py SPEC.json OUTDIR
SPEC: {"cli": [GiantLayers model args...], "base": BASE.mod, "nodes": [log tau_R...],
       "models": {TAG: [Delta T at each node (K)], ...}}"""
import sys, os, json, numpy as np
import giantlayers.atmos.model as M
from giantlayers.atmos import cli
from giantlayers.marcs_writer import read_document

spec = json.load(open(sys.argv[1])); out = sys.argv[2]; os.makedirs(out, exist_ok=True)
base = read_document(spec["base"])
lt0 = np.array([r[0] for r in base.structure]); T0 = np.array([r[3] for r in base.structure])
nodes = np.array(spec["nodes"], float)
TARGET = {}

def dT_at(lt, vals):
    """Delta T at log tau_R values, piecewise linear through the node values (constant beyond the end nodes).

    Parameters
    ----------
    lt : numpy.ndarray
        log tau_R.
    vals : sequence of float
        Delta T at the nodes (K).

    Returns
    -------
    numpy.ndarray
        Delta T (K).
    """
    return np.interp(lt, nodes, np.asarray(vals, float), left=vals[0], right=vals[-1])

def fixed_T(self, n_iter=0, **kw):
    """Replacement for GiantLayers ``Atmosphere.iterate``: impose T(tau) instead of radiative equilibrium.

    Sets T = T_base + Delta T, solves hydrostatic equilibrium and the radiative transfer at that fixed T, and records the
    energy diagnostics (emergent Teff and the flux-conservation error per depth) in ``TARGET['diag']``.

    Parameters
    ----------
    self : giantlayers.atmos.model.Atmosphere
        The model being built.
    n_iter : int, optional
        Ignored.
    **kw
        Ignored.

    Returns
    -------
    giantlayers.atmos.model.Atmosphere
        The model, marked converged.
    """
    self.T = np.interp(self.log_tau, lt0, T0) + dT_at(self.log_tau, TARGET["dT"])
    self.Pg = None
    self.hydrostatic(sweeps=10)
    self.resample(self.log_tau)
    # energy diagnostics of the prescribed T(tau): total (radiative + convective) flux vs the target at each
    # interface, and the emergent flux as an effective temperature
    Ht = self.flux_target(); Htot = self.rt["F"] + self.conv["F"] / (4 * np.pi); ferr = Htot / Ht - 1
    tif = np.sqrt(self.tau[1:] * self.tau[:-1])
    TARGET["diag"] = dict(teff_emergent=float(self.s.teff * (self.rt["Hsurf"] / Ht[0]) ** 0.25),
                          log_tau_if=np.log10(tif).tolist(), ferr=ferr.tolist())
    print("emergent Teff %.1f K; flux error at log tau -3,-2,-1,0,+0.5: %s" % (TARGET["diag"]["teff_emergent"],
          np.round(np.interp([-3, -2, -1, 0, 0.5], np.log10(tif), ferr), 4).tolist()), flush=True)
    self.converged = True
    self.history = []
    print("fixed-T model: T(tau=1) %.0f, T0 %.0f" % (np.interp(0.0, self.log_tau, self.T), self.T[0]), flush=True)
    return self

M.Atmosphere.iterate = fixed_T
for tag, vals in spec["models"].items():
    fn = os.path.join(out, tag + ".mod")
    if os.path.exists(fn):
        continue
    TARGET["dT"] = vals
    cli.main(["model"] + spec["cli"] + ["--start", spec["base"], "--iterations", "1", "--output", fn + ".tmp"])
    os.replace(fn + ".tmp", fn)
    if "diag" in TARGET:
        json.dump(TARGET.pop("diag"), open(fn + ".flux.json", "w"))
    print(tag, "written", flush=True)
