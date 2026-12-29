"""Text-box schematic of the SEMA joint inversion.

Boxes for the inputs (starting models, line data, spectra), the forward model, the measurement, the joint fit and
the output, joined by arrows, with a strip at the bottom listing what anchors the solution (marked with a dagger).
The paper now uses the illustrated version (``plot_schematic_art.py``); this one is kept as a compact reference.

Usage
-----
    python plot_schematic.py [OUTSTEM]

Writes ``OUTSTEM.pdf`` and ``OUTSTEM.png`` (default ``schematic``).
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

INK, MUTE, BOX, EDGE, RED = "#1f1f1f", "#555555", "#efefef", "#8a8a8a", "#8B1A1A"
plt.rcParams.update({"font.family": "serif", "font.size": 7.6, "mathtext.fontset": "dejavuserif"})
Y0 = 12                                               # everything but the anchors strip sits above this (data units)


def box(ax, x, y, w, h, title, lines, fc=BOX, dagger=()):
    """Draw a rounded box with a bold title and a list of text lines.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Full-figure axes, x in 0-100 and y in 0-77 (data units).
    x, y : float
        Lower-left corner, in data units; `y` is measured above the anchors strip (offset by ``Y0``).
    w, h : float
        Width and height, in data units.
    title : str
        Bold title at the top left.
    lines : list of str
        Body lines; a line starting with two spaces is a continuation and is drawn in gray.
    fc : str, optional
        Fill color.
    dagger : tuple of int, optional
        Indices of body lines to mark with a red dagger at the right edge (an anchor of the solution).
    """
    y = y + Y0
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.0", fc=fc, ec=EDGE, lw=0.8))
    ax.text(x + 1.2, y + h - 1.4, title, ha="left", va="top", weight="bold", color=INK, fontsize=8.2)
    yy = y + h - 4.6
    for i, s in enumerate(lines):
        ax.text(x + 1.2, yy, s, ha="left", va="top", color=INK if not s.startswith("  ") else MUTE)
        if i in dagger:
            ax.text(x + w - 1.0, yy + 0.2, r"$\dagger$", ha="right", va="top", color=RED, fontsize=9)
        yy -= 2.75


def arrow(ax, p, q, rad=0.0, txt=None, off=(0, 0)):
    """Draw an arrow between two points, with an optional italic label at its middle.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Full-figure axes (data units, as in `box`).
    p, q : tuple of float
        Start and end points; y is measured above the anchors strip (offset by ``Y0``).
    rad : float, optional
        Curvature of the arc (0 = straight).
    txt : str, optional
        Label text.
    off : tuple of float, optional
        Offset of the label from the arrow's midpoint, in data units.
    """
    p = (p[0], p[1] + Y0); q = (q[0], q[1] + Y0)
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=9, lw=0.9, color=MUTE,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=2, shrinkB=2))
    if txt:
        ax.text((p[0] + q[0]) / 2 + off[0], (p[1] + q[1]) / 2 + off[1], txt, ha="center", va="center", color=MUTE,
                fontsize=7, style="italic")


def main(out):
    """Draw the schematic and write it as PDF and PNG.

    Parameters
    ----------
    out : str
        Output path stem; writes ``out + ".pdf"`` and ``out + ".png"``.
    """
    fig = plt.figure(figsize=(7.1, 5.45))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 77); ax.axis("off")

    # inputs (top row)
    box(ax, 68, 45, 31, 19, "Spectra", ["Sun: IAG flux + center-to-limb atlas", "  (14 $\\mu$ angles)",
                                        "17 stars: ESPRESSO, PEPSI (optical)", "12 stars: CRIRES$+$ (H band)",
                                        "Interferometric $T_{\\rm eff}$ (GBS v3)"], dagger=(0, 4))
    box(ax, 34.5, 45, 31, 19, "Line data", ["Atoms: Gaia-ESO, lab $\\log gf$", "  Fe I/II, Ti, Ca, Cr, Mg I, C I, [O I] ...",
                                            "Molecules: TiO (ExoMol), MgH, CN,", "  CO, OH (ab initio band strengths)",
                                            "Windows $\\pm$2.5 Å, telluric-free"], dagger=(0, 2))
    box(ax, 1, 45, 31, 19, "Starting models", ["GiantLayers 1D LTE atmospheres",
                                               "  at each star's $T_{\\rm eff}$, $\\log g$, [M/H]",
                                               "$\\Delta T$ at 9 nodes, $\\log\\tau_R$", "  $-4 \\ldots +0.5$ (linear between)"])

    # middle row: forward model -> measurement -> joint fit
    box(ax, 1, 20, 31, 21, "Forward model (synspec)", ["Current model, plus each node",
                                                       "  perturbed by $+50$ K, and $v_t+0.3$",
                                                       "Synthesize every window", "  (optical + H band)",
                                                       "$\\Rightarrow$ Jacobian $\\partial\\log W/\\partial T_j$",
                                                       "  and $\\partial T_{\\rm eff}/\\partial T_j$"])
    box(ax, 34.5, 20, 31, 21, "Measurement", ["Per line: strength factor $a$ of the", "  observed vs model profile",
                                              "  (fit within $\\pm$0.35 Å of the line,", "  local continuum, same FWHM)",
                                              "$\\Rightarrow \\log a$ = log(EW$_{\\rm obs}$/EW$_{\\rm mod}$)",
                                              "Clip at 5 MAD per species"])
    box(ax, 68, 9, 31, 32, "Joint fit (all stars at once)", ["Per star: $\\Delta T$ at 9 nodes, $\\Delta v_t$",
                                                             "Per star: one abundance per species",
                                                             "  CO$\\to$C I, OH$\\to$O I, MgH$\\to$Mg I,",
                                                             "  TiO$\\to$Ti I (tied); CN free (N)",
                                                             "Shared: one offset per line", "  with prior = lab gf error",
                                                             "Molecular band scale fixed at 0 dex",
                                                             "$T_{\\rm eff}$ row (emergent flux)",
                                                             "Smoothing on $\\Delta T$ (looser at top)"], dagger=(2, 4, 6, 7))

    # output
    box(ax, 34.5, 1, 31, 15, "Output: new T($\\tau$) per star", ["$T_{\\rm new} = T_{\\rm cur} + \\Delta T$",
                                                                "Bootstrap over lines for errors",
                                                                "Iterate until steps $\\lesssim$ errors",
                                                                "  (rebuild Jacobian if steps are large)"])
    # anchors strip (bottom)
    ax.plot([1, 99], [11.4, 11.4], color=EDGE, lw=0.6)
    ax.text(1.5, 10.6, r"$\dagger$", color=RED, fontsize=10, va="top")
    ax.text(4, 10.4, "What anchors the solution", weight="bold", color=INK, va="top", fontsize=8.2)
    anch = [("Lab and ab initio gf values: line strengths are not free parameters", 1, 5.6),
            ("The Sun's center-to-limb spectra fix the shared line offsets", 1, 3.3),
            ("Interferometric $T_{\\rm eff}$: the total flux of every model", 1, 1.0),
            ("Atomic lines of the same element (C I, [O I], Mg I, Ti I)", 52, 5.6),
            ("fix each molecule's abundance, so CO, OH, MgH and TiO", 52, 3.3),
            ("constrain the temperature, not the abundance", 52, 1.0)]
    for t, x, y in anch:
        ax.text(x + 3, y + 1.4, t, color=INK, va="top", fontsize=7.2)

    # arrows
    arrow(ax, (16.5, 45), (16.5, 41.5))                # starting models -> forward model
    arrow(ax, (44, 45), (26, 41.5))                    # line data -> forward model
    arrow(ax, (50, 45), (50, 41.5))                    # line data -> measurement (which lines, where)
    arrow(ax, (76, 45), (58, 41.5))                    # spectra -> measurement
    arrow(ax, (90, 45), (90, 41.5), txt=r"$T_{\rm eff}$", off=(3.5, 0))   # interferometric Teff -> fit
    arrow(ax, (32.2, 30.5), (34.3, 30.5))              # forward -> measurement
    arrow(ax, (65.7, 30.5), (67.8, 30.5))              # measurement -> fit
    arrow(ax, (83.5, 9), (65.7, 8.5), rad=-0.2)        # fit -> output
    arrow(ax, (34.3, 8.5), (16.5, 19.8), rad=-0.3, txt="next iteration", off=(-8, -3))
    fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=200)
    print(out)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "schematic")
