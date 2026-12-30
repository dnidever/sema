SEMA: Semi-Empirical Model Atmospheres
======================================

SEMA measures the temperature structure T(τ) of cool stars from their high-resolution spectra. It starts from 1D
LTE radiative-equilibrium models (GiantLayers) and fits a temperature correction ΔT at nine optical depths,
using the strengths of hundreds of atomic and molecular lines that form at different depths. The fit is made for
many stars at once, with line gf values shared by all stars and held to their laboratory errors.

.. image:: ../figures/schematic_art.png
   :alt: The SEMA iteration: model atmosphere, synthetic spectra, comparison with data, joint fit of all stars.
   :width: 100%

.. toctree::
   :maxdepth: 2
   :caption: User guide

   overview
   install
   tempest
   config
   outputs

.. toctree::
   :maxdepth: 2
   :caption: Reference

   api/index

.. toctree::
   :maxdepth: 1
   :caption: Design notes

   notes

Indices
-------

* :ref:`genindex`
* :ref:`modindex`
