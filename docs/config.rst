Joint-fit configuration
=======================

``scripts/forward/fit_joint.py CONFIG.json OUTPREFIX`` reads one JSON configuration. The configurations of the
giant sample live on Tempest in ``models/giants/cfg/*.json``; they are made by ``giants/make_cfg.py`` or
``giants/add_stars_cfg.py`` from a Sun + Arcturus base config (``scripts/forward/joint_w25_*.json``), extended by
``mol/setup_mol.py``, ``nir/setup_h.py``, ``cno/setup_cno.py`` and ``mg/setup_mg.py``, and advanced one iteration
with ``giants/next_cfg.py``.

Paths in a star entry are relative to its ``dir``, except the ``teff`` file names, which are absolute.

Top-level keys
--------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Key
     - Default
     - Meaning
   * - ``nodes``
     - required
     - log τ\ :sub:`R` of the ΔT nodes, e.g. ``[-4.0, -3.0, -2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5]``. Must match
       the nodes of the Jacobian models.
   * - ``lam``
     - ``3e-3``
     - Weight of the second-difference smoothing of each star's ΔT (per K²). Larger is smoother.
   * - ``lam_w``
     - all 1
     - Per-row smoothing weights, ``len(nodes) - 2`` values; row *m* is centered on node *m* + 1. Values below 1
       loosen the smoothing there (used to let the upper layers move).
   * - ``stars``
     - required
     - List of star entries (below). The first star's species abundances are absorbed by the shared line
       offsets unless ``gf_prior`` is set or ``line_offsets`` is false.
   * - ``lines``
     - ``data/linelists/sun_lines.csv``
     - Target-line table, relative to the repository root. Only rows with ``tell_free`` are used. Must be the list
       the comparisons were made with (the molecular and near-IR setups write combined lists).
   * - ``meas``
     - ``"ew"``
     - Measurement: ``"ew"`` uses log(EW\ :sub:`obs`/EW\ :sub:`model`) per line from the comparison rows;
       ``"a"`` uses the window line-strength factor log a.
   * - ``nboot``
     - ``100``
     - Number of bootstrap resamplings over lines, for the errors.
   * - ``line_offsets``
     - ``true``
     - Fit one offset per line shared by all stars. ``false``: no line offsets, species offsets for every star
       (laboratory gf values taken as they are).
   * - ``gf_prior``
     - none
     - Hold each line offset to 0 ± its laboratory error: ``{"floor": 0.02, "default": 0.05}`` (dex). The width
       is the quoted ``e_loggf`` floored at ``floor``, or ``default`` where none is quoted.
   * - ``sig_nir``
     - star ``sig``
     - Line σ floor (dex) for lines at λ ≥ 10000 Å.
   * - ``mol``
     - none
     - Molecular features (below).

Molecules: ``mol``
------------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Key
     - Default
     - Meaning
   * - ``species``
     - ``[]``
     - Molecular species in the line table, e.g. ``["CN", "MgH", "TiO"]``.
   * - ``line_sig``
     - ``0.03``
     - Prior width (dex) of each molecular line's offset: ab initio gf values are tight from line to line.
   * - ``band_sig``
     - ``0.3``
     - Prior width (dex) of each molecule's shared band scale.
   * - ``tie``
     - ``{}``
     - Species ties: the molecule shares the abundance offset of an atomic species, e.g.
       ``{"TiO": "Ti I", "MgH": "Mg I"}``, so that it measures temperature rather than abundance.
   * - ``ref``
     - ``{}``
     - Star name -> reference star for the molecular-purity flags. A molecular feature is used in a star only if
       the column ``ok_<ref>`` of the line table is true (the feature is dominated by its molecule in that
       reference star).

Star entries
------------

.. list-table::
   :header-rows: 1
   :widths: 18 18 64

   * - Key
     - Default
     - Meaning
   * - ``name``
     - required
     - Star name (``sun``, ``arcturus`` or a ``giants.json`` name). Keys the output.
   * - ``dir``
     - required
     - Directory of the star's models and syntheses.
   * - ``jac``
     - required
     - Synthesis (npz) of the model the Jacobian is taken about, e.g. ``it0_v1.6.npz``.
   * - ``pert``
     - required
     - Name pattern of the +50 K node syntheses, with ``{j}`` for the node index, e.g. ``it0p{j}_v1.6.npz``.
   * - ``cur``
     - required
     - Synthesis of the current model (the one being corrected).
   * - ``cmp``
     - required
     - Comparison of the current model with the spectrum (``*_cmpw.json``, from ``compare_flux.py`` or
       ``compare_obs.py``). Its ``half`` sets the EW integration half-width.
   * - ``half``
     - (recorded)
     - Half-width (Å) used for the comparison; the fit reads the value stored in the comparison file.
   * - ``sig``
     - ``0.01``
     - Line σ (dex): set it to the star's residual rms, so stars are weighted fairly against each other and
       against the T\ :sub:`eff` row.
   * - ``spectra``
     - all
     - Subset of the comparison's spectra to use, e.g. ``["flux"]`` or ``["mu1.00", "flux"]``.
   * - ``vt2``, ``dvt``
     - none
     - Synthesis of the Jacobian model at v\ :sub:`t` + ``dvt`` (km/s); adds a Δv\ :sub:`t` column for the star.
   * - ``ld``
     - none
     - Sun only: add continuum limb-darkening rows (Neckel 2005) with this σ (dex).
   * - ``teff``
     - none
     - Emergent-flux row: ``{"value": K, "sig": K, "jac": ..., "pert": ..., "cur": ...}``, where the file names
       point to the ``*.mod.flux.json`` diagnostics of the Jacobian, node (``{j}``) and current models.
   * - ``fluxcons``
     - none
     - Flux-conservation rows (needs ``teff``): ``{"taus": [0.0, 0.25, 0.5], "sig": 0.05}``; the total flux error
       is pulled to zero at these log τ.
   * - ``mindepth``, ``maxdepth``
     - ``0.02``, none
     - ``meas = "a"`` only: window model-depth limits.
   * - ``freeze``
     - false
     - Read by ``giants/iterate.py``: the star stays in the fit but its model is not updated.

Example
-------

A star entry as written by ``giants/make_cfg.py``:

.. code-block:: json

   {
     "name": "7psc",
     "dir": "/home/group/davidnidever/sema/models/giants/7psc",
     "jac": "it0_v1.6.npz",
     "pert": "it0p{j}_v1.6.npz",
     "cur": "it0_v1.6.npz",
     "cmp": "it0_v1.6_cmpw.json",
     "half": 0.35,
     "vt2": "it0_v1.9.npz",
     "dvt": 0.3,
     "sig": 0.03,
     "teff": {
       "value": 4227,
       "sig": 77,
       "jac": "/home/group/davidnidever/sema/models/giants/7psc/it0{j}.mod.flux.json",
       "pert": "/home/group/davidnidever/sema/models/giants/7psc/it0p{j}.mod.flux.json",
       "cur": "/home/group/davidnidever/sema/models/giants/7psc/it0.mod.flux.json"
     }
   }
