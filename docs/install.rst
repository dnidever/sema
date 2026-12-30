Installation and requirements
=============================

SEMA is a research code: a small Python package (``python/sema``) plus command-line scripts (``scripts/``). There
is no installer; the scripts put the package on ``sys.path`` themselves.

Getting the code
----------------

.. code-block:: bash

   git clone https://github.com/dnidever/sema.git
   cd sema

The package is imported as ``sema`` from ``python/``. Several scripts add ``ROOT/code`` to ``sys.path``: in the
Tempest working area (``/home/group/davidnidever/sema``) that folder holds a copy of the ``sema`` package, so
refresh it after changing ``python/sema``. Elsewhere, add ``python/`` to ``PYTHONPATH``:

.. code-block:: bash

   export PYTHONPATH=$PWD/python:$PYTHONPATH

Python packages
---------------

* Python 3.9 or newer
* numpy, scipy, pandas
* astropy (reading spectra, barycentric corrections)
* matplotlib (plots only)

External codes
--------------

* **synspec** (dnidever/synspec): the ``synspec54`` binary on ``PATH`` and the Python wrapper in
  ``~/projects/synspec/python`` (see :mod:`sema.synth`). Use the build with the fixed molecular partition functions
  (IPFEXO=2, December 2026); older builds make molecular lines too weak.
* **GiantLayers**: base radiative-equilibrium models and the fixed-T node models (``scripts/forward/mkmodels.py``)
  run in the GiantLayers environment (``giantlayers.atmos``, ``giantlayers.marcs_writer``, LTE chemistry tables).
* **MARCS models** (``MARCS_v3_2016``): starting models and the reference abundance pattern for GiantLayers.

Data
----

* Line lists: the Gaia-ESO list (Heiter et al. 2021, ``data/linelists/ges_heiter2021.tsv.gz``), synple's
  ``gfATO.19.11`` and ``gfMOLsun.20``, and ExoMol TiO (``gfTiO.20.11``). The target lines are in
  ``data/linelists/sun_lines.csv`` (and the molecular and near-IR extensions).
* Observed spectra: reduced products ``data/obs/<HIP>_<INSTRUMENT>.npz`` (see :doc:`outputs`), made from ESO
  phase-3 archive files, the PEPSI library and the IAG solar atlases by the scripts in ``scripts/reduce``.

Building this documentation
---------------------------

The documentation needs only Sphinx, the furo theme, myst-parser and numpy; the heavy dependencies are mocked and
the scripts are never imported or run.

.. code-block:: bash

   python -m venv docsenv
   docsenv/bin/pip install --prefer-binary -r docs/requirements.txt
   docsenv/bin/sphinx-build -W docs docs/_build/html
