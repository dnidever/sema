"""synspec54 runs for SEMA: flux and specific intensities I(mu) on short windows.

synspec computes intensities at chosen mu when fort.55 ends with the record `NMU0 ANG0 IFLUX` (NMU0 < 0: the mu
values follow on the next record; IFLUX = 1: intensities on unit 10, lines, and unit 18, the two continuum points;
each frequency is `wave flux` then the NMU0 intensities). The dnidever/synspec Python wrapper does not write that
record, so write55 is wrapped here; nothing in synspec itself is changed."""
import os, io, shutil, tempfile, contextlib, numpy as np

SYN = os.path.expanduser("~/projects/synspec")

def _synthesis():
    """Import and return the dnidever/synspec ``synthesis`` module.

    Adds ``SYN/python`` (``~/projects/synspec/python``) to ``sys.path`` on first use, so the import happens only when a
    synthesis is actually run.

    Returns
    -------
    module
        The ``synspec.synthesis`` module.
    """
    import sys
    if SYN + "/python" not in sys.path:
        sys.path.insert(0, SYN + "/python")
    from synspec import synthesis
    return synthesis

def _read_units(fn, nmu):
    """Read a synspec intensity file (fort.10 or fort.18) written with the NMU0 < 0 record.

    Parameters
    ----------
    fn : str
        Path of the unit file. Each frequency point is ``wave flux I(mu_1) ... I(mu_nmu)``.
    nmu : int
        Number of mu values requested.

    Returns
    -------
    wave : numpy.ndarray
        Unique wavelengths (A, air), sorted, shape (nwave,).
    flux : numpy.ndarray
        Flux at each wavelength, shape (nwave,).
    I : numpy.ndarray
        Specific intensities, shape (nwave, nmu).
    """
    tok = np.array(open(fn).read().split(), float)
    a = tok.reshape(-1, 2 + nmu)
    w, i = np.unique(a[:, 0], return_index=True)
    return w, a[i, 1], a[i, 2:]

def synth(model, w0, w1, linelists, mh=0.0, am=0.0, abundances=None, vmicro=1.0, mus=None, workdir=None, keep=False):
    """Synthesize the flux, and optionally specific intensities I(mu), of a model on one window.

    Wraps ``synspec.synthesis.do_synspec``; when ``mus`` is given the fort.55 written by the wrapper is extended with
    the ``NMU0 ANG0 IFLUX`` record so that synspec also writes intensities (units 10 and 18). Runs in a temporary
    directory, which is removed afterwards unless ``keep`` is set.

    Parameters
    ----------
    model : str
        MARCS-format model atmosphere file (relative paths are taken from the current directory).
    w0, w1 : float
        Window limits (A, air).
    linelists : list of str
        synspec line-list files (atomic text list first, then molecules).
    mh, am : float, optional
        [M/H] and [alpha/M] (dex) passed to synspec. Default 0.
    abundances : dict or None, optional
        Individual abundance changes, in the synspec wrapper's format.
    vmicro : float, optional
        Microturbulence (km/s). Default 1.0.
    mus : sequence of float or None, optional
        mu = cos(theta) values for the intensities. None (default): flux only.
    workdir : str or None, optional
        Parent directory for the temporary run directory. Default ``$TMPDIR`` or ``/tmp``.
    keep : bool, optional
        Keep the run directory (for debugging). Default False.

    Returns
    -------
    dict
        ``wave`` (A), ``flux`` and ``cont`` (flux and continuum, synspec units). If ``mus`` is given, also
        ``wave_I`` (A), ``flux_I``, ``I`` (nwave, nmu), ``Ic`` (nwave, nmu; continuum intensity), ``Fc`` (continuum
        flux) and ``mus``. ``cont`` and ``Ic`` are linear in wavelength between synspec's two continuum points, which is
        adequate for windows of a few A.

    Notes
    -----
    Requires synspec54 on ``PATH`` and the dnidever/synspec Python wrapper in ``~/projects/synspec/python``.
    """
    S = _synthesis()
    orig = S.write55
    def write55(*a, **k):
        """Write fort.55 with the original wrapper, then append the intensity record if ``mus`` is set."""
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
