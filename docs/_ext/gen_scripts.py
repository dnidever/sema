"""Generate reStructuredText pages for the SEMA command-line scripts without importing them.

Most scripts in ``scripts/`` do their work at module level (they read ``sys.argv`` and start computing on
import), so autodoc cannot be used on them. This module reads each script with :mod:`ast` only: the module
docstring, the top-level functions and classes with their signatures and docstrings, and, for shell and Slurm
scripts, the leading comment block. Nothing in ``scripts/`` is ever executed by a documentation build.

The pages are written to ``docs/api/scripts/`` (ignored by git) each time Sphinx starts.
"""
import ast
import io
import os

import docutils.core
import docutils.utils

# Script folders documented, in page order, with a one-line description of each.
GROUPS = [
    ("forward", "Forward modeling and the joint fit: node models, synspec windows, comparisons, the fit, plots."),
    ("forward/giants", "Giant and dwarf sample: per-star setup, joint-fit configs and the iteration driver."),
    ("forward/mol", "Molecular features (TiO, MgH, CN): line selection and the molecular extension of a config."),
    ("forward/nir", "Near-IR (CRIRES+ H band) windows."),
    ("forward/cno", "C, N and O lines (C I, [C I], [O I], CO, OH)."),
    ("forward/mg", "Mg I lines tied to MgH."),
    ("response_functions", "Response functions of synthetic spectra to T(tau) perturbations."),
    ("reduce", "Reduction of the observed spectra (ESO phase 3, PEPSI, solar atlases)."),
    ("catalog", "Target catalogs, archive coverage and line selection."),
    ("download", "Data downloads."),
]
SHELL_EXT = (".sh", ".sbatch")


def _rst_ok(text):
    """Check whether text parses as reStructuredText without warnings.

    Parameters
    ----------
    text : str
        Candidate reStructuredText.

    Returns
    -------
    bool
        True if docutils reports no warnings or errors.
    """
    err = io.StringIO()
    docutils.core.publish_doctree(text, settings_overrides=dict(report_level=2, halt_level=5, warning_stream=err))
    return err.getvalue().strip() == ""


def _block(text, indent=""):
    """Format a docstring as reStructuredText, or as a literal block if it does not parse cleanly.

    Parameters
    ----------
    text : str
        Docstring (already dedented).
    indent : str, optional
        Indentation added to every line.

    Returns
    -------
    list of str
        Lines of reStructuredText.
    """
    text = text.strip("\n")
    if _rst_ok(text):
        body = text.splitlines()
    else:
        body = ["::", ""] + ["   " + line for line in text.splitlines()]
    return [indent + line if line.strip() else "" for line in body]


def _napoleon(doc, app):
    """Convert a NumPy-style docstring to reStructuredText with napoleon.

    Parameters
    ----------
    doc : str
        Docstring.
    app : sphinx.application.Sphinx
        Sphinx application, for the napoleon configuration.

    Returns
    -------
    str
        reStructuredText.
    """
    from sphinx.ext.napoleon.docstring import NumpyDocstring
    return str(NumpyDocstring(doc, app.config, app=app, what="function"))


def _title(text, char):
    """Return a reStructuredText section title underlined with ``char``."""
    return [text, char * len(text), ""]


def _python_page(path, rel, modname, app):
    """Build the page of one Python script.

    Parameters
    ----------
    path : str
        Absolute path of the script.
    rel : str
        Path relative to the repository root (shown as the title).
    modname : str
        Dotted name used for the ``py:module`` target, e.g. ``scripts.forward.fit_joint``.
    app : sphinx.application.Sphinx
        Sphinx application.

    Returns
    -------
    list of str
        Lines of the page.
    """
    src = open(path, encoding="utf-8").read()
    tree = ast.parse(src)
    out = _title(rel, "=")
    out += [f".. py:module:: {modname}", "   :no-index:", ""]
    doc = ast.get_docstring(tree)
    if doc:
        # Script docstrings are plain text whose line breaks matter (usage lines, option lists), so the first line
        # is shown as the summary and the rest verbatim.
        first, _, rest = doc.strip("\n").partition("\n")
        out += _block(first) + [""]
        if rest.strip():
            out += [".. code-block:: text", ""] + ["   " + l if l.strip() else "" for l in rest.splitlines()]
    else:
        out += ["*(no module docstring)*"]
    out += [""]
    defs = [n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))]
    # functions defined inside "if __name__ == '__main__':" are rare; module-level ones are what users call
    if defs:
        out += _title("Functions and classes", "-")
        for n in defs:
            if isinstance(n, ast.ClassDef):
                out += [f".. py:class:: {n.name}", "   :no-index:", ""]
            else:
                out += [f".. py:function:: {n.name}({ast.unparse(n.args)})", "   :no-index:", ""]
            d = ast.get_docstring(n)
            if d:
                out += _block(_napoleon(d, app), "   ")
            out += [""]
    out += _title("Source", "-")
    out += [f".. literalinclude:: /../{rel}", "   :language: python", ""]
    return out


def _shell_page(path, rel):
    """Build the page of one shell or Slurm script: its leading comment block, then the source.

    Parameters
    ----------
    path : str
        Absolute path of the script.
    rel : str
        Path relative to the repository root.

    Returns
    -------
    list of str
        Lines of the page.
    """
    out = _title(rel, "=")
    lines = open(path, encoding="utf-8").read().splitlines()
    sbatch = [l for l in lines if l.startswith("#SBATCH")]
    notes = [l.lstrip("#").strip() for l in lines if l.startswith("#") and not l.startswith(("#!", "#SBATCH"))]
    notes = notes[:6]
    if notes:
        out += [".. code-block:: text", ""] + ["   " + l for l in notes] + [""]
    if sbatch:
        out += ["Slurm options:", "", ".. code-block:: bash", ""] + ["   " + l for l in sbatch] + [""]
    out += _title("Source", "-")
    out += [f".. literalinclude:: /../{rel}", "   :language: bash", ""]
    return out


def generate(app):
    """Write the script pages and their index into ``docs/api/scripts/``.

    Connected to Sphinx's ``builder-inited`` event, so it runs before the sources are read.

    Parameters
    ----------
    app : sphinx.application.Sphinx
        Sphinx application.
    """
    docs = app.srcdir
    root = os.path.abspath(os.path.join(docs, ".."))
    outdir = os.path.join(docs, "api", "scripts")
    os.makedirs(outdir, exist_ok=True)
    index = _title("Scripts", "=")
    index += ["Command-line scripts in ``scripts/``. They are documented by reading their source; the pages are "
              "generated at build time and nothing is executed. Each page shows the script's usage line and "
              "description (its module docstring), its functions, and the source.", ""]
    written = set()
    for group, desc in GROUPS:
        gdir = os.path.join(root, "scripts", group)
        if not os.path.isdir(gdir):
            continue
        files = sorted(f for f in os.listdir(gdir) if f.endswith((".py",) + SHELL_EXT))
        if not files:
            continue
        index += _title(f"scripts/{group}/", "-") + [desc, "", ".. toctree::", "   :maxdepth: 1", ""]
        for f in files:
            rel = f"scripts/{group}/{f}"
            stem = rel[len("scripts/"):].replace("/", ".").rsplit(".", 1)[0] + ("" if f.endswith(".py") else "_" + f.rsplit(".", 1)[1])
            path = os.path.join(gdir, f)
            if f.endswith(".py"):
                page = _python_page(path, rel, "scripts." + rel[len("scripts/"):-3].replace("/", "."), app)
            else:
                page = _shell_page(path, rel)
            fn = os.path.join(outdir, stem + ".rst")
            text = "\n".join(page) + "\n"
            # rewrite only when changed, so incremental builds stay incremental
            if not os.path.exists(fn) or open(fn, encoding="utf-8").read() != text:
                open(fn, "w", encoding="utf-8").write(text)
            written.add(stem + ".rst")
            index.append(f"   {stem}")
        index.append("")
    text = "\n".join(index) + "\n"
    fn = os.path.join(outdir, "index.rst")
    if not os.path.exists(fn) or open(fn, encoding="utf-8").read() != text:
        open(fn, "w", encoding="utf-8").write(text)
    # remove pages of scripts that no longer exist
    for f in os.listdir(outdir):
        if f.endswith(".rst") and f != "index.rst" and f not in written:
            os.remove(os.path.join(outdir, f))


def setup(app):
    """Register the generator with Sphinx.

    Parameters
    ----------
    app : sphinx.application.Sphinx
        Sphinx application.

    Returns
    -------
    dict
        Extension metadata.
    """
    app.connect("builder-inited", generate)
    return dict(parallel_read_safe=True, parallel_write_safe=True)
