"""Joint T(tau) fit of several stars from equivalent widths, with gf errors shared between stars.
usage: fit_joint.py CONFIG.json OUTPREFIX

Per star: Delta T at the 9 log tau_R nodes (relative to the star's current model), optionally a vmicro change (if a
second base synthesis at another vmicro is given), and (except for the first star) one log-abundance offset per species.
Shared: one offset per line (gf error plus the first star's abundances), common to all stars and spectra.
So the Sun's center-to-limb data calibrate each line's gf, and another star's T(tau) is set by how its EWs differ
from what the calibrated lines predict, line by line (classical differential analysis, but for the structure).

Data: log10 a per window, the line-strength factor of obs = c + b (model_cur - 1), a = b/c, from compare_obs.py
(Sun: 14 mu + flux) or compare_flux.py (flux only). Shared offsets are per window.
Jacobian: log10 a of each +50 K node model against the jac model, both broadened with the comparison's FWHM (the same
estimator as the data); it is reused while the current model moves (quasi-Newton); rebuild when the step gets large.
Optional continuum limb-darkening rows for the Sun (Neckel 2005 fit), "ld": sigma in dex.
Second-difference smoothing of Delta T per star (lam, per K^2). Bootstrap over lines.

CONFIG: {"nodes": [...], "lam": 3e-3, "stars": [{"name", "dir", "jac": "base_v1.0.npz", "pert": "p{j}_v1.0.npz",
          "cur": "base_v1.0.npz", "cmp": "...json", "half": 0.25, "ld": 0.005, "vt2": "base_v2.0.npz", "dvt": 0.3}, ...]}"""
import sys, os, json, numpy as np, pandas as pd
CFG, OUT = sys.argv[1:3]
cfg = json.load(open(CFG))
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
nodes = np.array(cfg["nodes"]); nn = len(nodes); lam = cfg.get("lam", 3e-3); DT = 50.0
L = pd.read_csv(os.path.join(ROOT, cfg.get("lines", "data/linelists/sun_lines.csv"))); L = L[L.tell_free].reset_index(drop=True)
MOL = cfg.get("mol") or {}                # molecular features: {"species": [...], "line_sig": 0.03, "band_sig": 0.3, "tie": {"TiO": "Ti I"}}
MSP = set(MOL.get("species", [])); TIE = MOL.get("tie", {})

from scipy.ndimage import gaussian_filter1d
CL = 299792.458; DV = 0.1

def linfit(ob, m2):
    """Line-strength factor of one window by linear least squares.

    Fits ob = c + b (m2 - 1), the same estimator as ``compare_obs.py`` and ``compare_flux.py``.

    Parameters
    ----------
    ob : numpy.ndarray
        "Observed" profile (here: a perturbed model, broadened).
    m2 : numpy.ndarray
        Reference profile (the Jacobian model, broadened), on the same pixels.

    Returns
    -------
    float
        a = b / c.
    """
    X = np.vstack([np.ones(len(m2)), m2 - 1]).T
    (c, b), *_ = np.linalg.lstsq(X, ob, rcond=None); return b / c

def profiles(fn, fwhm, half):
    """Broadened model profiles per window, on the comparison's log-lambda grid.

    Parameters
    ----------
    fn : str
        ``synth_windows.py`` output (npz).
    fwhm : dict of str to float
        Spectrum name -> Gaussian FWHM (km/s). Names ``mu<value>`` use the intensity column of that mu,
        ``flux`` uses the flux.
    half : float
        Only pixels within +-half (A) of a target line are kept.

    Returns
    -------
    dict
        ``(spectrum name, window index)`` -> broadened profile at the near-line pixels.
    """
    z = np.load(fn); W = z["windows"]; mus = list(np.round(z["mus"], 2)); out = {}
    for i, (a, b) in enumerate(W):
        if f"w{i}_F" not in z.files:
            continue
        g = np.exp(np.arange(np.log(a), np.log(b), DV / CL))
        near = np.zeros(len(g), bool)
        for x in L.wave_air[(L.wave_air > a) & (L.wave_air < b)]:
            near |= np.abs(g - x) < half
        for name, fw in fwhm.items():
            if name == "flux":
                m = np.interp(g, z[f"w{i}_fwave"], z[f"w{i}_F"])
            else:
                m = np.interp(g, z[f"w{i}_wave"], z[f"w{i}_I"][:, mus.index(round(float(name[2:]), 2))])
            sig = fw / 2.3548 / DV
            out[(name, i)] = (gaussian_filter1d(m, sig) if sig > 0 else m)[near]
    return out

def model_ews(fn, half):
    """EWs per line from an unbroadened synthesis.

    Parameters
    ----------
    fn : str
        ``synth_windows.py`` output (npz).
    half : float
        Integration half-width around each line (A).

    Returns
    -------
    dict of int to numpy.ndarray
        Line index -> EWs (mA): one per synthesis mu value, then the flux.
    """
    z = np.load(fn); W = z["windows"]; nmu = len(z["mus"]); out = {}
    for li, x in enumerate(L.wave_air):
        k = np.nonzero((W[:, 0] < x) & (W[:, 1] > x))[0]
        if not len(k) or f"w{k[0]}_F" not in z.files:
            continue
        i = int(k[0]); g = np.linspace(x - half, x + half, 201); dl = g[1] - g[0]; ew = []
        if nmu:
            w = z[f"w{i}_wave"]; I = z[f"w{i}_I"]
            ew = [np.sum(1 - np.interp(g, w, I[:, m])) * dl * 1e3 for m in range(nmu)]
        ew.append(np.sum(1 - np.interp(g, z[f"w{i}_fwave"], z[f"w{i}_F"])) * dl * 1e3)
        out[li] = np.array(ew)
    return out

def loga(P, ref):
    """log10 of the line-strength factor of each window of P against ref.

    Parameters
    ----------
    P : dict
        Profiles of a perturbed model (from :func:`profiles`).
    ref : dict
        Profiles of the Jacobian model, same keys.

    Returns
    -------
    dict
        Key -> log10 a (a floored at 1e-3), for keys present in both.
    """
    return {k: np.log10(max(linfit(P[k], ref[k]), 1e-3)) for k in ref if k in P}

blocks = []       # per star: dict(rows, y, J (nrow, npar_star), species, sig, window index)
for st in cfg["stars"]:
    d = st["dir"]
    cmp_ = json.load(open(os.path.join(d, st["cmp"])))
    names = [k for k in cmp_ if k.startswith("mu")] + ["flux"]
    use = st.get("spectra")                     # optional subset of spectra, e.g. ["flux"] or ["mu1.00", "flux"]
    sel_names = [n for n in names if (use is None or n in use)]
    fwhm = {n: cmp_[n]["fwhm"] for n in names}; half = cmp_["flux"].get("half", 0.3)
    jac = profiles(os.path.join(d, st["jac"]), fwhm, half)
    pert = [loga(profiles(os.path.join(d, st["pert"].format(j=j)), fwhm, half), jac) for j in range(nn)]
    vt2 = loga(profiles(os.path.join(d, st["vt2"]), fwhm, half), jac) if st.get("vt2") else None
    rows, y, J, sp, li_, el, sg = [], [], [], [], [], [], []
    MEAS = cfg.get("meas", "ew")
    if MEAS == "ew":        # EW within +-half of each line, data continuum from the joint (c, a) window fit
        ej = model_ews(os.path.join(d, st["jac"]), half)
        ep = [model_ews(os.path.join(d, st["pert"].format(j=j)), half) for j in range(nn)]
        ec = model_ews(os.path.join(d, st["cur"]), half)
        ev = model_ews(os.path.join(d, st["vt2"]), half) if st.get("vt2") else None
        for s_i, name in enumerate(names):
            if name not in sel_names:
                continue
            for r in cmp_[name]["rows"]:
                li = r["line"]
                okc = "ok_" + MOL.get("ref", {}).get(st["name"], "")
                if L.species[li] in MSP and okc in L.columns and not bool(L[okc][li]):
                    continue                     # feature not dominated by its molecule in this star's reference star
                if li not in ej or r["ew_obs"] < 3 or r["ew_mod"] < 3 or ej[li][s_i] < 3 or ec[li][s_i] < 3:
                    continue
                y.append(np.log10(r["ew_obs"] / r["ew_mod"]))
                row = [np.log10(ep[j][li][s_i] / ej[li][s_i]) / DT for j in range(nn)]
                if ev is not None:
                    row.append(np.log10(ev[li][s_i] / ej[li][s_i]) / st["dvt"])
                J.append(row); sp.append(L.species[li]); rows.append(name); li_.append(li); el.append(L.Elow[li])
                sg.append(st.get("sig", 0.01) if L.wave_air[li] < 10000 else cfg.get("sig_nir", st.get("sig", 0.01)))   # near-IR rows: own floor
    for name in (names if MEAS == "a" else []):
        for w in cmp_[name]["wins"]:
            k = (name, w["win"])
            if k not in jac or w["a"] <= 0 or w["depth_mod"] < st.get("mindepth", 0.02):
                continue
            if st.get("maxdepth") and w["depth_mod"] > st["maxdepth"]:
                continue
            y.append(np.log10(w["a"]))
            row = [pert[j][k] / DT for j in range(nn)]
            if vt2 is not None:
                row.append(vt2[k] / st["dvt"])
            l0 = w["lines"][0]
            J.append(row); sp.append(L.species[l0]); rows.append(name); li_.append(w["win"]); el.append(L.Elow[l0])
            sg.append(np.hypot(st.get("sig", 0.01), w["ea"] / max(w["a"], 1e-3) / np.log(10)))
    J = np.array(J); y = np.array(y); sig = np.array(sg)
    spa = np.array(sp, dtype=object); yc = y.copy()      # clip about each species' median (molecular bands may be offset)
    for x_ in set(sp):
        yc[spa == x_] -= np.median(y[spa == x_])
    mad = 1.4826 * np.median(np.abs(yc)); ok = np.abs(yc) < 5 * mad
    print(f"{st['name']}: clipped {np.sum(~ok)} of {len(y)} window measurements (|y - median| > 5 MAD = {5 * mad:.3f} dex)")
    keep_ = np.nonzero(ok)[0]; J, y, sig = J[keep_], y[keep_], sig[keep_]
    sp, rows, li_, el = [list(np.array(v, dtype=object)[keep_]) for v in (sp, rows, li_, el)]
    li_ = [int(v) for v in li_]; el = [float(v) for v in el]; nline = len(y)
    if st.get("ld"):
        sys.path[:0] = [os.path.join(ROOT, "code"), os.path.join(ROOT, "python")]; from sema.obs.limbdark import ld
        def ldmod(fn):
            """Model continuum limb darkening, log10 Ic(mu)/Ic(1) per window, from a synthesis npz."""
            z = np.load(fn); W = z["windows"]; Ic = np.array([z[f"w{i}_Ic"] for i in range(len(W))])
            return W.mean(1), z["mus"], np.log10(Ic / Ic[:, [0]])
        wc, mus, lj = ldmod(os.path.join(d, st["jac"])); lc = ldmod(os.path.join(d, st["cur"]))[2]
        lp = [ldmod(os.path.join(d, st["pert"].format(j=j)))[2] for j in range(nn)]
        sw = np.unique([np.argmin(np.abs(wc - x)) for x in np.arange(4800, 8900, 350)])
        sm = np.nonzero((mus <= 0.95) & (mus >= 0.2))[0]; lo = np.log10(ld(wc, mus)); ex = []
        for i in sw:
            for k in sm:
                y = np.append(y, lo[i, k] - lc[i, k]); ex.append([(lp[j][i, k] - lj[i, k]) / DT for j in range(nn)] + ([0.0] if vt2 is not None else []))
                sp.append("LD"); rows.append(f"LD{mus[k]:.2f}"); li_.append(-1)
        J = np.vstack([J, ex]); sig = np.concatenate([sig, np.full(len(ex), st["ld"])])
    if st.get("teff"):     # emergent-flux (effective temperature) constraint, from GiantLayers energy diagnostics
        tf = st["teff"]; te = lambda f: json.load(open(f))["teff_emergent"]
        t0 = te(tf["jac"].format(j="")); row = [(te(tf["pert"].format(j=j)) - t0) / DT for j in range(nn)]
        y = np.append(y, tf["value"] - te(tf["cur"])); J = np.vstack([J, row + ([0.0] if vt2 is not None else [])])
        sig = np.append(sig, tf["sig"]); sp.append("TEFF"); rows.append("TEFF"); li_.append(-1)
        print(f"{st['name']}: Teff row: observed {tf['value']} +- {tf['sig']} K, current model emits {te(tf['cur']):.1f} K; "
              f"dTeff/dT(node) = {np.round(np.array(row), 3).tolist()}")
    if st.get("fluxcons"):  # flux-conservation prior: total (rad + conv) flux error -> 0 at the given log tau
        fc = st["fluxcons"]; tf = st["teff"]
        def fe(f):
            """Flux-conservation error of a model at the configured log tau values (from its ``*.mod.flux.json``)."""
            d = json.load(open(f)); return np.interp(fc["taus"], d["log_tau_if"], d["ferr"])
        f0 = fe(tf["jac"].format(j="")); fp = [fe(tf["pert"].format(j=j)) for j in range(nn)]; fcur = fe(tf["cur"])
        for m, lt in enumerate(fc["taus"]):
            row = [(fp[j][m] - f0[m]) / DT for j in range(nn)]
            y = np.append(y, -fcur[m]); J = np.vstack([J, row + ([0.0] if vt2 is not None else [])])
            sig = np.append(sig, fc["sig"]); sp.append("FCONS"); rows.append(f"FCONS{lt:+.2f}"); li_.append(-1)
        print(f"{st['name']}: flux-conservation rows at log tau {fc['taus']}: current error {np.round(fcur, 3).tolist()}")
    blocks.append(dict(name=st["name"], y=y, J=J, sp=np.array(sp), rows=np.array(rows), li=np.array(li_), sig=sig, el=np.array(el + [0.0] * (len(y) - nline)),
                       nline=nline, nv=1 if vt2 is not None else 0))
    print(f"{st['name']}: {nline} window measurements ({len(set(li_) - {-1})} windows), {len(y) - nline} LD points; "
          f"median y {np.median(y[:nline]):+.4f}, rms {np.std(y[:nline]):.4f}", flush=True)

def prev_offsets(st):
    """Total node offsets of a star's current model from its base (it0) model.

    Mirrors the bookkeeping in ``giants/iterate.py``: giants and dwarfs keep their offsets in
    ``models/giants/<name>/spec_<CUR>.json``; the Sun and Arcturus in ``scripts/forward/{sun,arc}_<CUR>.json``.

    Parameters
    ----------
    st : dict
        The star's entry in the fit config (uses ``name`` and ``cur``).

    Returns
    -------
    numpy.ndarray
        Offsets at the ``nn`` nodes, in K (zeros for the it0 model).

    Raises
    ------
    FileNotFoundError
        If the current model's spec file does not exist.
    """
    n = st["name"]; cur = st["cur"].split("_v")[0]
    if n in ("sun", "arcturus"):
        p = os.path.join(ROOT, "scripts/forward", ("sun" if n == "sun" else "arc") + f"_{cur}.json")
    elif cur == "it0":
        return np.zeros(nn)
    else:
        p = os.path.join(ROOT, "models/giants", n, f"spec_{cur}.json")
    return np.array(json.load(open(p))["models"][cur], float)

def node_diagnostics(b, tie):
    """How well a star's measurements constrain its temperature structure, node by node.

    The species offsets are free in the fit, so for each species the part of the Jacobian that a uniform abundance
    change can mimic is projected out first (in the 1/sigma-weighted space). What is left is what the lines can
    say about T(tau). Shared line offsets, vmicro and smoothing are ignored here.

    Parameters
    ----------
    b : dict
        A star block (keys ``J``, ``sig``, ``sp``, ``li``, ``name``).
    tie : dict
        Molecule-to-atom ties (``mol.tie``); tied species share one offset.

    Returns
    -------
    dict
        ``mode_err``: 1-sigma error (K) of each singular mode of the weighted Jacobian, best first;
        ``modes``: the matching node patterns (rows, unit length);
        ``node_err``: per species group, the error (K) a single node would have if it were the only free node.
    """
    Jw = b["J"][:, :nn] / b["sig"][:, None]; u = 1.0 / b["sig"]
    grp = np.array([tie.get(s, s) if l >= 0 else s for s, l in zip(b["sp"], b["li"])], dtype=object)
    for g in set(grp[b["li"] >= 0]):                     # remove what a free species offset can absorb
        k = grp == g; uk = u[k]
        Jw[k] -= np.outer(uk, uk @ Jw[k]) / (uk @ uk)
    s, V = np.linalg.svd(Jw, full_matrices=False)[1:]
    node_err = {}
    for g in sorted(set(b["sp"])):
        info = (Jw[b["sp"] == g] ** 2).sum(0)
        node_err[g] = np.where(info > 0, 1 / np.sqrt(np.maximum(info, 1e-30)), np.inf)
    return dict(mode_err=1 / s, modes=V, node_err=node_err)

if cfg.get("dump_jac"):                   # optional: save each star's measurement rows for offline checks
    np.savez(OUT + "_jac.npz", **{f"{b['name']}__{k}": b[k] for b in blocks for k in ("J", "y", "sig", "sp", "li", "rows")})
DIAG = {}
for b in blocks:                                          # print the constraint diagnostics for every star
    dg = node_diagnostics(b, TIE); DIAG[b["name"]] = dg
    print(f"\n-- {b['name']}: T(tau) mode errors (K): " + " ".join(f"{e:.0f}" if e < 1e5 else "inf" for e in dg["mode_err"]))
    for m in range(3):
        print("   mode %d: %s" % (m, " ".join(f"{v:+.2f}" for v in dg["modes"][m])))
    print("   single-node error (K) by species, nodes " + " ".join(f"{x:+.1f}" for x in nodes))
    for g, e in dg["node_err"].items():
        print(f"   {g:6s} " + " ".join(f"{v:6.0f}" if v < 1e5 else "   inf" for v in e))

AMP = cfg.get("amp_sig")   # prior on the TOTAL offset from the base model, K per node (scalar or list); None = off
PREV = [prev_offsets(st) for st in cfg["stars"]] if AMP is not None or any("amp_sig" in st for st in cfg["stars"]) else None
def amp_sigma(st):
    """Per-node width (K) of the amplitude prior for one star: its own ``amp_sig`` if set, else the config's.

    Parameters
    ----------
    st : dict
        The star's entry in the fit config.

    Returns
    -------
    numpy.ndarray or None
        Width at each node in K (``inf`` = no prior at that node), or None if no prior applies.
    """
    a = st.get("amp_sig", AMP)
    if a is None:
        return None
    a = np.broadcast_to(np.array(a, float), (nn,)).copy(); a[~np.isfinite(a) | (a <= 0)] = np.inf
    return a

# --- parameter layout ---
lines_all = sorted(set(np.concatenate([b["li"][b["li"] >= 0] for b in blocks])))
LO = cfg.get("line_offsets", True)      # False: no shared line offsets, species offsets for every star (lab gf as is)
GP = cfg.get("gf_prior")                 # {"floor": 0.02, "default": 0.05}: line offsets held to 0 +- the lab gf error
if not LO:
    lines_all = []
if GP:                                   # each line's prior width: quoted lab error (floored), default if none quoted
    e = L.e_loggf.values; gsig = {l: max(GP.get("floor", 0.02), e[l]) if np.isfinite(e[l]) else GP.get("default", 0.05)
                                  for l in lines_all}
    for l in lines_all:                  # ab initio molecular gf: tight line-to-line, free band scale (below)
        if L.species[l] in MSP:
            gsig[l] = MOL.get("line_sig", 0.03)
col = 0; lay = []
for k, b in enumerate(blocks):
    spc = sorted(set(TIE.get(x, x) for x in b["sp"][b["li"] >= 0])) if (k > 0 or not LO or GP) else []
    lay.append(dict(t=col, v=col + nn if b["nv"] else None, s={s: col + nn + b["nv"] + j for j, s in enumerate(spc)}))
    col += nn + b["nv"] + len(spc)
lcol = {l: col + j for j, l in enumerate(lines_all)}; npar = col + len(lines_all)
bands = sorted(MSP & set(L.species[lines_all])) if len(lines_all) else []
bcol = {m: npar + j for j, m in enumerate(bands)}; npar += len(bands)     # one shared strength scale per molecule

def design(sel=None):
    """Build the design matrix of the joint fit.

    Columns: for each star, Delta T at the nodes, optionally d vmicro, and its species offsets; then one shared offset
    per line; then one strength scale per molecule. Rows: the star blocks' measurements, then the lab-gf prior rows
    (``gf_prior``) and the band-scale prior rows (``mol.band_sig``).

    Parameters
    ----------
    sel : list of numpy.ndarray or None, optional
        Per star, the measurement indices to use (with repeats, for the bootstrap). None: all.

    Returns
    -------
    A : numpy.ndarray
        Design matrix, shape (nrow, npar).
    y : numpy.ndarray
        Data (dex, or K for Teff rows).
    s : numpy.ndarray
        1-sigma errors of the rows.
    D : numpy.ndarray
        Second-difference smoothing rows of each star's Delta T (weighted by ``lam_w``).
    lid : numpy.ndarray
        Line index of each row (-1 LD/Teff/flux rows, -2 gf prior, -3 band prior).
    """
    A, y, s, lid = [], [], [], []
    for k, b in enumerate(blocks):
        idx = np.arange(len(b["y"])) if sel is None else sel[k]
        for i in idx:
            a = np.zeros(npar); a[lay[k]["t"]:lay[k]["t"] + nn] = b["J"][i, :nn]
            if b["nv"]:
                a[lay[k]["v"]] = b["J"][i, nn]
            l = b["li"][i]
            if l >= 0:
                if LO:
                    a[lcol[l]] = 1.0
                sk = TIE.get(b["sp"][i], b["sp"][i])
                if sk in lay[k]["s"]:
                    a[lay[k]["s"][sk]] = 1.0
                if b["sp"][i] in bcol:
                    a[bcol[b["sp"][i]]] = 1.0
            A.append(a); y.append(b["y"][i]); s.append(b["sig"][i]); lid.append(l)
    if GP and LO:                        # lab-gf prior rows (at the end, after all star blocks)
        for l in lines_all:
            a = np.zeros(npar); a[lcol[l]] = 1.0; A.append(a); y.append(0.0); s.append(gsig[l]); lid.append(-2)
    for m, c in bcol.items():            # weak prior on each molecular band scale
        a = np.zeros(npar); a[c] = 1.0; A.append(a); y.append(0.0); s.append(MOL.get("band_sig", 0.3)); lid.append(-3)
    if PREV is not None:                 # amplitude prior: (current offset + step) ~ 0 +- amp_sig, node by node
        for k, st in enumerate(cfg["stars"]):
            sa = amp_sigma(st)
            if sa is None:
                continue
            for j in range(nn):
                if np.isfinite(sa[j]):
                    a = np.zeros(npar); a[lay[k]["t"] + j] = 1.0
                    A.append(a); y.append(-PREV[k][j]); s.append(sa[j]); lid.append(-4)
    A = np.array(A); y = np.array(y); s = np.array(s)
    D = []
    LW = cfg.get("lam_w") or [1.0] * (nn - 2)   # per-row smoothing weight (row m is centered on node m+1); < 1 loosens
    for k in range(len(blocks)):
        for m in range(nn - 2):
            d = np.zeros(npar); d[lay[k]["t"] + m:lay[k]["t"] + m + 3] = np.sqrt(LW[m]) * np.array([1, -2, 1]); D.append(d)
    # weak prior on the species/line offsets' overall level so a star's species offsets and the shared line
    # offsets are not degenerate (first star's species are absorbed by the line offsets by construction)
    return A, y, s, np.array(D), np.array(lid)

def solve(A, y, s, D):
    """Regularized weighted least squares.

    Minimizes |(A x - y) / s|^2 + lam |D x|^2; parameters that no row constrains are left at zero.

    Parameters
    ----------
    A, y, s, D : numpy.ndarray
        As returned by :func:`design`.

    Returns
    -------
    numpy.ndarray
        Parameter vector, length npar.
    """
    keep = np.abs(A).sum(0) > 0
    AA = np.vstack([A[:, keep] / s[:, None], np.sqrt(lam) * D[:, keep]]); yy = np.concatenate([y / s, np.zeros(len(D))])
    x = np.zeros(npar); x[keep] = np.linalg.lstsq(AA, yy, rcond=None)[0]; return x

A, y, s, D, lid = design(); x = solve(A, y, s, D); res = y - A @ x
rng = np.random.default_rng(1); boot = []
for bb in range(cfg.get("nboot", 100)):
    ul = sorted(set(np.concatenate([b["li"][b["li"] >= 0] for b in blocks])))
    pick = rng.choice(ul, len(ul)); cnt = {l: 0 for l in ul}
    for l in pick:
        cnt[l] += 1
    sel = []
    for b in blocks:
        idx = [i for i in range(len(b["y"])) for _ in range(cnt.get(b["li"][i], 1) if b["li"][i] >= 0 else 1)]
        sel.append(np.array(idx, int))
    Ab, yb, sb, Db, _ = design(sel); boot.append(solve(Ab, yb, sb, Db))
B = np.array(boot); out = dict(nodes=nodes.tolist(), stars={})
mrow = lid >= -1                         # measurement rows only (the prior rows are in other units)
print("joint: %d measurements, %d parameters (%d shared line offsets); rms %.4f -> %.4f dex" %
      (mrow.sum(), npar, len(lines_all), np.std(y[mrow]), np.std(res[mrow])))
for k, b in enumerate(blocks):
    m0 = sum(len(bb["y"]) for bb in blocks[:k]); r = res[m0:m0 + len(b["y"])]; yk = y[m0:m0 + len(b["y"])]
    t = lay[k]["t"]; dT = x[t:t + nn]; eT = B[:, t:t + nn].std(0)
    rel = dT - dT[nn - 3]; erel = (B[:, t:t + nn] - B[:, [t + nn - 3]]).std(0)
    print(f"\n== {b['name']}: lines rms {np.std(yk[:b['nline']]):.4f} -> {np.std(r[:b['nline']]):.4f} dex"
          + (f"; LD rms {np.std(yk[b['sp'] == 'LD']):.4f} -> {np.std(r[b['sp'] == 'LD']):.4f}" if (b["sp"] == "LD").any() else ""))
    for j in range(nn):
        print(f"  log tau_R {nodes[j]:+.1f}: dT {dT[j]:+7.1f} +- {eT[j]:5.1f} K   rel(-0.5) {rel[j]:+7.1f} +- {erel[j]:5.1f}")
    print("  mean dT %+.1f +- %.1f K" % (dT.mean(), B[:, t:t + nn].mean(1).std()))
    st = dict(dT=dT.tolist(), edT=eT.tolist(), rel=rel.tolist(), erel=erel.tolist())
    kf = np.nonzero(b["sp"] == "FCONS")[0]
    if len(kf):
        print("  flux error: current %s, after fit %s" % (np.round(-yk[kf], 3).tolist(), np.round(-r[kf], 3).tolist()))
    kt = np.nonzero(b["sp"] == "TEFF")[0]
    if len(kt):
        print("  Teff row: data - current %+.1f K, residual after fit %+.1f K" % (yk[kt[0]], r[kt[0]]))
    if b["nv"]:
        v = lay[k]["v"]; print("  d vmicro %+.3f +- %.3f km/s" % (x[v], B[:, v].std())); st["dvt"] = [float(x[v]), float(B[:, v].std())]
    for s_, c in lay[k]["s"].items():
        print(f"  {s_:6s} offset vs first star {x[c]:+.3f} +- {B[:, c].std():.3f} dex")
    st["species"] = {s_: [float(x[c]), float(B[:, c].std())] for s_, c in lay[k]["s"].items()}
    # residual trends: vs Elow and log EW for the flux lines
    li = b["li"][:b["nline"]]; fl = b["rows"][:b["nline"]] == "flux"
    if fl.sum() > 10:
        c = np.polyfit(b["el"][:b["nline"]][fl], r[:b["nline"]][fl], 1)
        print("  flux residual slope vs Elow %+.4f dex/eV" % c[0])
    out["stars"][b["name"]] = st
lo = np.array([x[lcol[l]] for l in lines_all]) if LO else np.zeros(1)
print("\nshared line offsets: rms %.3f dex (gf errors + first-star abundance)" % lo.std())
if GP and LO:
    z = lo / np.array([gsig[l] for l in lines_all])
    print("gf prior: offsets / lab sigma: rms %.2f, |z| > 2 for %d of %d lines, > 3 for %d" % (np.sqrt(np.mean(z ** 2)), np.sum(np.abs(z) > 2), len(z), np.sum(np.abs(z) > 3)))
    for sp_ in sorted(set(L.species[lines_all])):
        k_ = np.array([L.species[l] == sp_ for l in lines_all])
        print("  %-6s %3d lines: mean offset %+.3f, rms %.3f, mean z %+.2f" % (sp_, k_.sum(), lo[k_].mean(), lo[k_].std(), z[k_].mean()))
for m, c in bcol.items():
    print("band scale %-4s %+.3f +- %.3f dex" % (m, x[c], B[:, c].std()))
out["bands"] = {m: [float(x[c]), float(B[:, c].std())] for m, c in bcol.items()}
out["line_offsets"] = {int(l): float(v) for l, v in zip(lines_all, lo)}
json.dump(out, open(OUT + ".json", "w"), indent=1)
np.savez(OUT + ".npz", y=y, res=res, lid=lid)
