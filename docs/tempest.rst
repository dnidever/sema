Running on Tempest
==================

All heavy computing (models, syntheses, comparisons and fits) runs on the Tempest cluster at MSU. A laptop is for
editing and quick checks only.

Layout
------

* Working area: ``/home/group/davidnidever/sema`` (the group disk, which is fast for many small files).
* Models and syntheses: ``models/`` (``models/giants/<star>/``, ``models/sun_jac_w25``, ``models/arc_jac_w25``).
* Joint-fit configs and results: ``models/giants/cfg/<name>.json`` and ``models/giants/cfg/fit_<name>.json``.
* Logs: ``models/logs/``.
* Python: ``/home/group/davidnidever/synspec/apogee2/validation/env/bin/python``, run with ``PYTHONNOUSERSITE=1``
  and ``-I`` so that ``~/.local`` does not leak in. The GiantLayers jobs source
  ``/home/x51j468/giantlayers-atmos/jobs/env.sh``.
* synspec: ``$HOME/bin`` first on ``PATH``, so the fixed ``synspec54`` build is used.

Slurm
-----

Every job uses the ``unsafe`` partition:

.. code-block:: bash

   #SBATCH -A group-davidnidever -p unsafe --requeue

Do not use ``priority``: it is shared with the rest of the group and limited. ``unsafe`` jobs can be preempted, so
every job must be restartable, which the SEMA jobs are by construction:

* **Skip finished outputs.** Each task checks for its output first (``[ -s $O ] && exit 0``; ``mkmodels.py`` skips
  existing ``.mod`` files; ``synth_windows.py`` exits if its npz exists and builds the line lists only once, marked
  by a ``done`` file).
* **Write each output in one step.** Results are written to a temporary name and renamed
  (``os.replace(OUT + ".tmp.npz", OUT)``, ``mv $O.tmp $O``), so a preempted job never leaves a partial file that
  a restart would take as finished.
* ``--requeue`` lets Slurm restart a preempted task, which then resumes where it stopped.

Slurm commands are on ``PATH`` only in a login shell. Batch the work into few ssh calls on one connection:

.. code-block:: bash

   ssh tempest 'bash -l -s' <<'EOF'
   cd /home/group/davidnidever/sema
   squeue -u $USER
   EOF

One iteration
-------------

``scripts/forward/giants/iter.sh FITNAME NEW`` runs one full iteration for every star of a joint fit, as a chain of
dependent jobs:

1. ``giants/iterate.py``: new node offsets = current + fitted ΔT, written to ``spec_<NEW>.json`` per star, plus the
   task lists ``models/giants/{synth,cmp}_<NEW>.txt``;
2. ``giants/models.sbatch`` (array over stars) and ``mkmodels.sbatch`` (Sun, Arcturus): the fixed-T models;
3. ``giants/synth.sbatch`` and ``synth_windows.sbatch``: synspec windows (``WHALF=2.5`` Å windows; flux only, except
   for the Sun);
4. ``giants/cmp.sbatch`` and ``cmp_w25.sbatch``: comparisons with the spectra (``*_cmpw.json``).

The job ids are saved in ``models/giants/jobs_<NEW>.txt``. Then make the next config and fit:

.. code-block:: bash

   python -I scripts/forward/giants/next_cfg.py models/giants/cfg/FIT.json NEW models/giants/cfg/FIT_NEW.json
   sbatch scripts/forward/giants/fit.sbatch FIT_NEW

``fit.sbatch`` takes config names without ``.json`` (in ``models/giants/cfg/``) and writes
``fit_<name>.json`` and ``fit_<name>.npz`` next to them.

Setting up a new star
---------------------

1. Add the star to ``scripts/forward/giants.json`` (name, HIP, T\ :sub:`eff` and its error, log g, [Fe/H], [α/Fe],
   mass, v\ :sub:`t`, MARCS starting model, instrument).
2. ``python -I scripts/forward/giants/setup.py ROOT it0 NAME SUFFIX`` writes the base-model command and the
   Jacobian spec (``jac_it0.json``: base plus +50 K at each node) and the task lists.
3. Run the base model, the Jacobian models, the syntheses (at v\ :sub:`t` and v\ :sub:`t` + 0.3 km/s) and the
   comparison, then add the star to a config with ``giants/add_stars_cfg.py`` (or ``make_cfg.py``).
