Outputs
=======

Joint fit: ``fit_<name>.json``
------------------------------

``fit_joint.py CONFIG OUTPREFIX`` writes ``OUTPREFIX.json`` and ``OUTPREFIX.npz``. The JSON holds:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Key
     - Meaning
   * - ``nodes``
     - log τ\ :sub:`R` of the nodes (as in the config).
   * - ``stars``
     - One entry per star name, below.
   * - ``bands``
     - Molecule -> ``[scale, error]``: the shared band strength scale (dex) of each molecule in ``mol.species``.
   * - ``line_offsets``
     - Line index (row of the line table, after the ``tell_free`` cut) -> shared offset (dex): the gf error,
       plus the first star's abundance when the first star has no species offsets.

Each ``stars`` entry:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Key
     - Meaning
   * - ``dT``
     - ΔT at each node (K), relative to the star's current model (``cur``). Add it to the current node offsets
       for the next iteration (``giants/iterate.py``).
   * - ``edT``
     - Bootstrap 1σ error of ``dT`` (K), from line noise only (not model systematics).
   * - ``rel``
     - ΔT relative to its value at node ``len(nodes) - 3`` (log τ\ :sub:`R` = −0.5 for the standard nodes): the
       shape of the correction, free of an overall shift (K).
   * - ``erel``
     - Bootstrap 1σ error of ``rel`` (K).
   * - ``dvt``
     - ``[change, error]`` of the microturbulence (km/s), present when the star has ``vt2``.
   * - ``species``
     - Species -> ``[offset, error]`` (dex): the star's abundance offset per species (or tied group) relative to
       the shared line offsets.

The npz holds the stacked rows of the last solution: ``y`` (data), ``res`` (residuals, data − model) and ``lid``
(line index per row; −1 for limb-darkening, T\ :sub:`eff` and flux rows, −2 for gf-prior rows, −3 for band-prior
rows). The fit also prints, per star, the residual rms before and after, ΔT per node, the T\ :sub:`eff` and flux
checks, and per species the line-offset statistics against the gf prior.

Intermediate products
---------------------

Node models (``mkmodels.py``)
   ``<TAG>.mod`` (MARCS format) and ``<TAG>.mod.flux.json`` with ``teff_emergent`` (K), ``log_tau_if`` (log τ at
   the layer interfaces) and ``ferr`` (fractional total-flux error at each interface).

Syntheses (``synth_windows.py``, ``<TAG>_v<VMICRO>.npz``)
   ``windows`` (nwin, 2; Å), ``mus``, ``vmicro`` (km/s), and per window *i*: ``w{i}_fwave``, ``w{i}_F`` (flux
   over continuum); with intensities also ``w{i}_wave``, ``w{i}_I`` (nwave, nmu; intensity over continuum
   intensity) and ``w{i}_Ic`` (continuum intensity at mid-window).

Comparisons (``compare_flux.py``, ``*_cmpw.json``)
   One entry per spectrum (``flux``; for the Sun also ``mu1.00`` ... ``mu0.20`` from ``compare_obs.py``) with
   ``fwhm`` (km/s), ``half`` (Å), ``cont`` (continuum mode), ``chi`` (total χ² against FWHM), ``wins`` (per window:
   ``win``, ``dv``, ``c``, ``a``, ``ea``, ``rms``, ``lines``, ``depth_mod``) and ``rows`` (per line: ``line``,
   ``win``, ``dv``, ``scale``, ``depth_obs``, ``depth_mod``, ``ew_obs`` and ``ew_mod`` in mÅ).

Reduced spectra (``data/obs/<HIP>_<INSTRUMENT>.npz``)
   ``wave`` (air, stellar rest frame, Å), ``flux`` (normalized, telluric-corrected), ``err``, ``mask`` (bits:
   1 bad pixel, 2 telluric T < 0.85 (masked), 4 telluric-corrected, 8 clipped outlier, 16 no continuum),
   ``tell`` (telluric transmission), ``seg`` (segment index), wavelength QA (``wq_w``, ``wq_dv``, ``wq_src``) and
   ``meta`` (JSON string). See :func:`sema.obs.reduce.reduce_star`.
