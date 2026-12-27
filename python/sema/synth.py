"""synspec54 runs for SEMA: flux and specific intensities I(mu) on short windows.

synspec computes intensities at chosen mu when fort.55 ends with the record `NMU0 ANG0 IFLUX` (NMU0 < 0: the mu
values follow on the next record; IFLUX = 1: intensities on unit 10, lines, and unit 18, the two continuum points;
each frequency is `wave flux` then the NMU0 intensities). The dnidever/synspec Python wrapper does not write that
record, so write55 is wrapped here; nothing in synspec itself is changed."""
import os, io, shutil, tempfile, contextlib, numpy as np

SYN = os.path.expanduser("~/projects/synspec")

def _synthesis():
    import sys
    if SYN + "/python" not in sys.path:
        sys.path.insert(0, SYN + "/python")
    from synspec import synthesis
    return synthesis

def _read_units(fn, nmu):
    tok = np.array(open(fn).read().split(), float)
    a = tok.reshape(-1, 2 + nmu)
    w, i = np.unique(a[:, 0], return_index=True)
    return w, a[i, 1], a[i, 2:]

def synth(model, w0, w1, linelists, mh=0.0, am=0.0, abundances=None, vmicro=1.0, mus=None, workdir=None, keep=False):
    """Spectrum of `model` (MARCS-format file) on [w0, w1] A (air).
    Returns dict(wave, flux, cont) and, if mus is given, intensities `I` (nwave, nmu) and continuum `Ic` (nwave, nmu);
    cont/Ic are linear in wavelength between synspec's two continuum points (fine for windows of a few A)."""
    S = _synthesis()
    orig = S.write55
    def write55(*a, **k):
        orig(*a, **k)
        if mus is not None:
            with open("fort.55", "a") as f:
                f.write(" %d 0. 1\n" % (-len(mus)))
                f.write(" " + " ".join("%.4f" % m for m in mus) + "\n")
    wd = tempfile.mkdtemp(prefix="sema", dir=workdir or os.environ.get("TMPDIR", "/tmp")); cwd = os.getcwd()
    os.chdir(wd)
    try:
        S.write55 = write55
        with contextlib.redirect_stdout(io.StringIO()):
            flux, cont, wave = S.do_synspec("a", os.path.abspath(os.path.join(cwd, model)) if not os.path.isabs(model) else model,
                                            linelists, mh, am, abundances, [w0, w1], dw=None, vmicro=vmicro)
        out = dict(wave=wave, flux=flux, cont=cont)
        if mus is not None:
            w, F, I = _read_units("fort.10", len(mus))
            wc, Fc, Ic = _read_units("fort.18", len(mus))
            out.update(wave_I=w, flux_I=F, I=I,
                       Ic=np.array([np.interp(w, wc, Ic[:, k]) for k in range(len(mus))]).T,
                       Fc=np.interp(w, wc, Fc), mus=np.asarray(mus))
        return out
    finally:
        S.write55 = orig
        os.chdir(cwd)
        if not keep:
            shutil.rmtree(wd, ignore_errors=True)
